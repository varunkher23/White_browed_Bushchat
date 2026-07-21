# =============================================================================
# 04_persistence.R — multi-season (dynamic) occupancy (spOccupancy::tPGOcc)
# =============================================================================
# Fits a dynamic occupancy model across the four winters (primary periods) to
# characterise year-to-year turnover. Competing set: null vs stratum2 on the
# initial-occupancy sub-model; detection is ~1.
#
# This tPGOcc build returns the latent occupancy states z[iter, site, season]
# rather than explicit persistence/colonisation parameters, so we DERIVE the
# transition rates from consecutive-season z pairs (see z_transitions):
#   persistence  = P(occupied t+1 | occupied t)
#   colonization = P(occupied t+1 | empty t)
#   extinction   = 1 - persistence
# Reported for all sites, and separately for Grassland-only vs Agri-only subsets.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(spOccupancy)
})

source("Cursor_repo/config.R")
ensure_dirs()

occ_long <- read.csv(file.path(INTERMEDIATE_DIR, "occupancy_long.csv"), stringsAsFactors = FALSE) %>%
  # Supplemental grids are approved for their year-wise season only, not the
  # four-season dynamic occupancy analysis.
  filter(!is_yearwise_only_site(analysis_site))

# --- Build the 3-D detection array y[site, season, visit] --------------------
# tPGOcc expects site x primaryPeriod x replicate; ragged visit counts padded NA.
sites <- sort(unique(occ_long$analysis_site))
seasons <- WINTER_SEASONS
max_v <- occ_long %>%
  group_by(analysis_site, Survey_Season) %>%
  summarise(nv = n(), .groups = "drop") %>%
  pull(nv) %>%
  max()

y <- array(NA_integer_, dim = c(length(sites), length(seasons), max_v),
           dimnames = list(sites, seasons, paste0("v", seq_len(max_v))))

for (i in seq_len(nrow(occ_long))) {
  s <- as.character(occ_long$analysis_site[i])
  t <- as.character(occ_long$Survey_Season[i])
  v <- occ_long$visit[i]
  if (s %in% sites && t %in% seasons) {
    y[s, t, v] <- occ_long$y[i]
  }
}

occ_covs <- occ_long %>%
  select(analysis_site, stratum2, stratum_prot, landcover3) %>%
  distinct() %>%
  filter(analysis_site %in% sites)
occ_covs <- occ_covs[match(sites, occ_covs$analysis_site), ]
rownames(occ_covs) <- sites
for (v in c("stratum2", "stratum_prot", "landcover3")) {
  occ_covs[[v]] <- factor(occ_covs[[v]])
}
occ_covs <- occ_covs[, c("stratum2", "stratum_prot", "landcover3"), drop = FALSE]

model_defs <- list(
  null = ~ 1,
  stratum2 = ~ stratum2
)

fit_tpgocc <- function(psi_formula, label) {
  data_list <- list(y = y, occ.covs = occ_covs)
  # Initialise z per site-season at the observed max (1 if ever detected there).
  z_init <- apply(y, c(1, 2), function(site_season) {
    m <- max(site_season, na.rm = TRUE)
    if (!is.finite(m)) 0 else as.integer(m)
  })
  inits <- list(alpha = 0, beta = 0, z = z_init)
  priors <- list(
    alpha.normal = list(mean = 0, var = 2.72),
    beta.normal = list(mean = 0, var = 2.72)
  )
  # Adaptive-MCMC sampler: total posterior draws = n.batch * batch.length = 5000
  # per chain. `tuning` gives starting step sizes for the adaptively-tuned params.
  n.batch <- 200
  batch.length <- 25
  tuning <- list(beta = 0.3, alpha = 0.3, sigma.sq.t = 0.5, phi = 0.5)
  tryCatch(
    tPGOcc(
      occ.formula = psi_formula,
      det.formula = ~ 1,
      data = data_list,
      inits = inits,
      priors = priors,
      tuning = tuning,
      n.batch = n.batch,
      batch.length = batch.length,
      n.omp.threads = 1,
      verbose = TRUE,
      n.report = 50,
      n.burn = 1000,
      n.thin = 2,
      n.chains = N_CHAINS
    ),
    error = function(e) {
      message("tPGOcc failed for ", label, ": ", conditionMessage(e))
      NULL
    }
  )
}

# tPGOcc uses phi for persistence or separate colonization/extinction depending on version.
# Standard MacKenzie model: colonization (gamma) and extinction (epsilon); persistence = 1 - eps.
# In spOccupancy tPGOcc, parameters typically include beta (occ), alpha (det),
# and either phi (persistence) or gamma/epsilon. Inspect after fit.

# --- Fit both candidate models and select by WAIC ---------------------------
rows <- list()
fits <- list()
for (nm in names(model_defs)) {
  message("Persistence model: ", nm)
  fit <- fit_tpgocc(model_defs[[nm]], nm)
  fits[[nm]] <- fit
  waic <- NA_real_
  if (!is.null(fit)) {
    waic <- tryCatch(as.numeric(waicOcc(fit)["WAIC"]), error = function(e) NA_real_)
  }
  rows[[nm]] <- data.frame(
    model = nm,
    converged = !is.null(fit),
    WAIC = waic,
    stringsAsFactors = FALSE
  )
}

tab <- bind_rows(rows) %>% filter(converged) %>% arrange(WAIC)
if (nrow(tab) > 0) {
  tab$delta_WAIC <- tab$WAIC - min(tab$WAIC, na.rm = TRUE)
  complexity <- c(null = 0, stratum2 = 1)
  cand <- tab %>% filter(delta_WAIC <= 2 | is.na(delta_WAIC))
  cand$complexity <- complexity[cand$model]
  best <- cand %>% arrange(complexity, WAIC) %>% slice(1)
  tab$selected <- tab$model == best$model
} else {
  tab$selected <- logical(0)
  tab$delta_WAIC <- numeric(0)
}
write.csv(tab, file.path(OUTPUT_DIR, "04_persistence_model_compare.csv"), row.names = FALSE)

best_name <- tab$model[tab$selected][1]
fit <- if (!is.na(best_name)) fits[[best_name]] else NULL

persist_summary <- c(
  "# Multi-season occupancy / persistence",
  "",
  paste0("- Sites: ", length(sites)),
  paste0("- Seasons: ", paste(seasons, collapse = ", ")),
  paste0("- Best initial-psi model: **", best_name, "**"),
  ""
)

if (!is.null(fit)) {
  # Dump the fit object's component names — used to discover which persistence
  # parametrisation this spOccupancy build exposes (phi vs epsilon vs only z).
  nm <- names(fit)
  writeLines(nm, file.path(OUTPUT_DIR, "04_tPGOcc_components.txt"))

  # Try each known parametrisation in turn; fall through to z-derived rates.
  persist_est <- NULL
  if (!is.null(fit$phi.samples)) {
    # Direct persistence parameter phi (if present).
    ph <- as.numeric(fit$phi.samples)
    persist_est <- data.frame(
      group = "all",
      quantity = "persistence_phi",
      mean = mean(ph),
      lcl = as.numeric(quantile(ph, 0.025)),
      ucl = as.numeric(quantile(ph, 0.975)),
      n_sites = length(sites)
    )
  } else if (!is.null(fit$epsilon.samples)) {
    # Extinction parameter epsilon; persistence = 1 - epsilon.
    ep <- as.numeric(fit$epsilon.samples)
    pr <- 1 - ep
    persist_est <- data.frame(
      group = "all",
      quantity = c("extinction", "persistence_1_minus_eps"),
      mean = c(mean(ep), mean(pr)),
      lcl = c(as.numeric(quantile(ep, 0.025)), as.numeric(quantile(pr, 0.025))),
      ucl = c(as.numeric(quantile(ep, 0.975)), as.numeric(quantile(pr, 0.975))),
      n_sites = length(sites)
    )
  } else if (!is.null(fit$z.samples) && length(dim(fit$z.samples)) == 3) {
    # Derive transition rates from the latent occupancy states z[iter, site,
    # season] (this build's route). For each posterior draw, pool all
    # consecutive season pairs and count transitions; optionally restrict to a
    # subset of sites (site_idx) for the Grassland/Agri splits. Working per draw
    # propagates posterior uncertainty into the CIs.
    z_transitions <- function(zs, site_idx = NULL, group_label = "all") {
      if (!is.null(site_idx)) zs <- zs[, site_idx, , drop = FALSE]
      n_iter <- dim(zs)[1]
      n_seasons <- dim(zs)[3]
      pers <- numeric(n_iter)
      coln <- numeric(n_iter)
      for (i in seq_len(n_iter)) {
        stay <- 0   # occupied -> occupied
        occ <- 0    # occupied at t (denominator for persistence)
        colon <- 0  # empty -> occupied
        empty <- 0  # empty at t (denominator for colonization)
        for (t in seq_len(n_seasons - 1)) {
          z0 <- zs[i, , t]
          z1 <- zs[i, , t + 1]
          occ <- occ + sum(z0 == 1, na.rm = TRUE)
          stay <- stay + sum(z0 == 1 & z1 == 1, na.rm = TRUE)
          empty <- empty + sum(z0 == 0, na.rm = TRUE)
          colon <- colon + sum(z0 == 0 & z1 == 1, na.rm = TRUE)
        }
        pers[i] <- if (occ > 0) stay / occ else NA_real_
        coln[i] <- if (empty > 0) colon / empty else NA_real_
      }
      data.frame(
        group = group_label,
        quantity = c("persistence_from_z", "colonization_from_z", "extinction_from_z"),
        mean = c(mean(pers, na.rm = TRUE), mean(coln, na.rm = TRUE), 1 - mean(pers, na.rm = TRUE)),
        lcl = c(as.numeric(quantile(pers, 0.025, na.rm = TRUE)),
                as.numeric(quantile(coln, 0.025, na.rm = TRUE)),
                1 - as.numeric(quantile(pers, 0.975, na.rm = TRUE))),
        ucl = c(as.numeric(quantile(pers, 0.975, na.rm = TRUE)),
                as.numeric(quantile(coln, 0.975, na.rm = TRUE)),
                1 - as.numeric(quantile(pers, 0.025, na.rm = TRUE))),
        n_sites = if (is.null(site_idx)) dim(zs)[2] else length(site_idx),
        stringsAsFactors = FALSE
      )
    }

    zs <- fit$z.samples
    persist_est <- z_transitions(zs, NULL, "all")

    # Grassland-only / Agri-only subsets. occ_covs rows are aligned to `sites`,
    # which is the same order as dim 2 of the z array, so positional indexing is
    # safe. Require >=2 sites for a subset to be meaningful.
    for (lv in c("Grassland", "Agri")) {
      idx <- which(as.character(occ_covs$stratum2) == lv)
      if (length(idx) >= 2) {
        persist_est <- rbind(persist_est, z_transitions(zs, idx, lv))
      }
    }
  }

  if (!is.null(fit$gamma.samples)) {
    ga <- as.numeric(fit$gamma.samples)
    gdf <- data.frame(
      group = "all",
      quantity = "colonization",
      mean = mean(ga),
      lcl = as.numeric(quantile(ga, 0.025)),
      ucl = as.numeric(quantile(ga, 0.975)),
      n_sites = length(sites)
    )
    persist_est <- if (is.null(persist_est)) gdf else rbind(persist_est, gdf)
  }

  if (!is.null(persist_est)) {
    write.csv(persist_est, file.path(OUTPUT_DIR, "04_persistence_estimates.csv"), row.names = FALSE)
    persist_summary <- c(
      persist_summary,
      "## Estimates: all sites, and Grassland-only vs Agri-only",
      paste0("- [", persist_est$group, "] ", persist_est$quantity, ": ",
             round(persist_est$mean, 3), " (",
             round(persist_est$lcl, 3), "\u2013",
             round(persist_est$ucl, 3), "), n_sites=", persist_est$n_sites),
      ""
    )
  } else {
    persist_summary <- c(
      persist_summary,
      "Could not extract persistence; see `04_tPGOcc_components.txt`.",
      ""
    )
  }
  saveRDS(fit, file.path(INTERMEDIATE_DIR, "04_best_tPGOcc.rds"))
}

writeLines(persist_summary, file.path(OUTPUT_DIR, "04_persistence_summary.md"))
message("Persistence done.")
