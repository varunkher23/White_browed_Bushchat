# =============================================================================
# 04_persistence.R — multi-season (dynamic) occupancy (spOccupancy::tPGOcc)
# =============================================================================
# Fits a dynamic occupancy model across the four winters (primary periods) to
# characterise year-to-year turnover. Competing set: null vs stratum2 on the
# initial-occupancy sub-model; detection is ~1.
#
# This tPGOcc build returns the latent occupancy states z[iter, site, season]
# rather than explicit persistence/colonisation parameters, so we DERIVE the
# year-wise occupancy and transition rates from z (see z_occupancy /
# z_transitions):
#   occupancy_t  = mean_i z[i, t]          (finite-sample occupancy)
#   persistence  = P(occupied t+1 | occupied t)
#   colonization = P(occupied t+1 | empty t)
#   extinction   = 1 - persistence
# Occupancy is reported for every winter. Transitions are reported pooled
# across intervals (headline) and for each consecutive winter pair (the
# occupancy at t is the denominator for persistence into t+1).
# All of the above for all sites, and Grassland-only vs Agri-only subsets.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(spOccupancy)
})

source("Cursor_repo/config.R")
ensure_dirs()

occ_long <- read.csv(file.path(INTERMEDIATE_DIR, "occupancy_long.csv"), stringsAsFactors = FALSE) %>%
  # Supplemental grids enter year-wise and pooled single-season analyses, but
  # are omitted from four-season dynamic occupancy (surveyed in one winter only).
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

# Competing set: null vs stratum2 on **initial occupancy** (occ.formula); detection
# is ~1 throughout. tPGOcc does not expose separate gamma/epsilon formulas in this
# build — turnover is inferred from latent z, not stratum-covariate turnover.
model_defs <- list(
  null = list(
    formula = ~ 1,
    description = "Initial occupancy ~ 1"
  ),
  stratum2 = list(
    formula = ~ stratum2,
    description = "Initial occupancy ~ stratum2 (Grassland vs Agri)"
  )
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
waic_row <- function(fit) {
  if (is.null(fit)) {
    return(c(elpd = NA_real_, pD = NA_real_, WAIC = NA_real_))
  }
  w <- tryCatch(waicOcc(fit), error = function(e) NULL)
  if (is.null(w)) return(c(elpd = NA_real_, pD = NA_real_, WAIC = NA_real_))
  c(elpd = as.numeric(w["elpd"]), pD = as.numeric(w["pD"]), WAIC = as.numeric(w["WAIC"]))
}

initial_psi_summary <- function(fit) {
  if (is.null(fit) || is.null(fit$beta.samples)) return(NULL)
  b <- fit$beta.samples
  cn <- colnames(b)
  plogis <- function(x) 1 / (1 + exp(-x))
  if (length(cn) == 1L) {
    x <- as.numeric(b[, 1L])
    return(data.frame(
      stratum2 = "all",
      psi_mean = mean(plogis(x)),
      psi_lcl = as.numeric(quantile(plogis(x), 0.025)),
      psi_ucl = as.numeric(quantile(plogis(x), 0.975)),
      stringsAsFactors = FALSE
    ))
  }
  int <- as.numeric(b[, 1L])
  gr <- int + as.numeric(b[, 2L])
  bind_rows(
    data.frame(
      stratum2 = "Agri",
      psi_mean = mean(plogis(int)),
      psi_lcl = as.numeric(quantile(plogis(int), 0.025)),
      psi_ucl = as.numeric(quantile(plogis(int), 0.975)),
      stringsAsFactors = FALSE
    ),
    data.frame(
      stratum2 = "Grassland",
      psi_mean = mean(plogis(gr)),
      psi_lcl = as.numeric(quantile(plogis(gr), 0.025)),
      psi_ucl = as.numeric(quantile(plogis(gr), 0.975)),
      stringsAsFactors = FALSE
    )
  )
}

rows <- list()
fits <- list()
for (nm in names(model_defs)) {
  message("Persistence model: ", nm)
  fit <- fit_tpgocc(model_defs[[nm]]$formula, nm)
  fits[[nm]] <- fit
  w <- waic_row(fit)
  rows[[nm]] <- data.frame(
    model = nm,
    occ_formula = model_defs[[nm]]$description,
    converged = !is.null(fit),
    elpd = w["elpd"],
    pD = w["pD"],
    WAIC = w["WAIC"],
    stringsAsFactors = FALSE
  )
}

tab <- bind_rows(rows) %>% filter(converged) %>% arrange(WAIC)
if (nrow(tab) > 0) {
  tab$delta_WAIC <- tab$WAIC - min(tab$WAIC, na.rm = TRUE)
  complexity <- c(null = 0L, stratum2 = 1L)
  tab$complexity <- complexity[tab$model]
  cand <- tab %>% filter(delta_WAIC <= 2 | is.na(delta_WAIC))
  best <- cand %>% arrange(complexity, WAIC) %>% slice(1)
  tab$selected <- tab$model == best$model
  tab$waic_note <- ifelse(
    tab$delta_WAIC <= 2,
    "competitive (delta <= 2)",
    "not competitive"
  )
} else {
  tab$selected <- logical(0)
  tab$delta_WAIC <- numeric(0)
  tab$complexity <- integer(0)
  tab$waic_note <- character(0)
}
write.csv(tab, file.path(OUTPUT_DIR, "04_persistence_model_compare.csv"), row.names = FALSE)

psi_compare <- bind_rows(lapply(names(fits), function(nm) {
  sm <- initial_psi_summary(fits[[nm]])
  if (is.null(sm)) return(NULL)
  sm$model <- nm
  sm
}))
if (nrow(psi_compare) > 0) {
  write.csv(psi_compare, file.path(OUTPUT_DIR, "04_initial_psi_by_model.csv"), row.names = FALSE)
}

best_name <- if (nrow(tab) > 0 && any(tab$selected)) tab$model[tab$selected][1] else NA_character_
fit <- if (!is.na(best_name)) fits[[best_name]] else NULL

persist_summary <- c(
  "# Multi-season occupancy / persistence",
  "",
  paste0("- Sites: ", length(sites)),
  paste0("- Seasons: ", paste(seasons, collapse = ", ")),
  paste0("- Best initial-occupancy model (WAIC): **", best_name, "**"),
  "",
  "## Model comparison (WAIC)",
  "",
  "Competing models differ only in **initial occupancy** (`occ.formula`); detection is",
  "intercept-only and turnover is shared (derived from latent `z`).",
  "",
  "| Model | Initial occupancy | elpd | pD | WAIC | delta WAIC | Selected |",
  "|---|---|---:|---:|---:|---:|---|"
)

if (nrow(tab) > 0) {
  for (i in seq_len(nrow(tab))) {
    persist_summary <- c(
      persist_summary,
      paste0(
        "| ", tab$model[i], " | ", tab$occ_formula[i], " | ",
        round(tab$elpd[i], 2), " | ", round(tab$pD[i], 2), " | ",
        round(tab$WAIC[i], 2), " | ", round(tab$delta_WAIC[i], 2), " | ",
        if (tab$selected[i]) "yes" else "no", " |"
      )
    )
  }
  persist_summary <- c(
    persist_summary,
    "",
    paste0(
      "Selection rule: models with delta WAIC <= 2 are competitive; prefer the simpler ",
      "model among competitive candidates (null < stratum2)."
    ),
    "",
    "Full table: `04_persistence_model_compare.csv`.",
    ""
  )
  if (nrow(psi_compare) > 0) {
    persist_summary <- c(
      persist_summary,
      "### Initial occupancy by model (posterior mean, 95% CrI)",
      ""
    )
    for (mdl in unique(psi_compare$model)) {
      sub <- psi_compare[psi_compare$model == mdl, , drop = FALSE]
      persist_summary <- c(
        persist_summary,
        paste0("**", mdl, "** (`", model_defs[[mdl]]$description, "`):"),
        paste0(
          "- ", sub$stratum2, ": ", round(sub$psi_mean, 3), " (",
          round(sub$psi_lcl, 3), "\u2013", round(sub$psi_ucl, 3), ")"
        ),
        ""
      )
    }
    persist_summary <- c(
      persist_summary,
      "Initial psi by model: `04_initial_psi_by_model.csv`.",
      ""
    )
  }
} else {
  persist_summary <- c(persist_summary, "No models converged.", "")
}

if (!is.null(fit)) {
  # Dump the fit object's component names — used to discover which persistence
  # parametrisation this spOccupancy build exposes (phi vs epsilon vs only z).
  nm <- names(fit)
  writeLines(nm, file.path(OUTPUT_DIR, "04_tPGOcc_components.txt"))

  # Try each known parametrisation in turn; fall through to z-derived rates.
  persist_est <- NULL
  occ_est <- NULL
  persist_interval <- NULL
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
    # Derive occupancy and transition rates from latent z[iter, site, season].
    # Per-draw summaries propagate posterior uncertainty into the CIs.
    # Restricting to site_idx gives the Grassland / Agri splits (occ_covs rows
    # are aligned to `sites`, the same order as dim 2 of z).
    summarise_draws <- function(x, group_label, quantity, n_sites, interval = NA_character_,
                                season = NA_character_) {
      data.frame(
        group = group_label,
        interval = interval,
        season = season,
        quantity = quantity,
        mean = mean(x, na.rm = TRUE),
        lcl = as.numeric(quantile(x, 0.025, na.rm = TRUE)),
        ucl = as.numeric(quantile(x, 0.975, na.rm = TRUE)),
        n_sites = n_sites,
        stringsAsFactors = FALSE
      )
    }

    subset_z <- function(zs, site_idx = NULL) {
      if (is.null(site_idx)) zs else zs[, site_idx, , drop = FALSE]
    }

    occ_draws <- function(zs, t) {
      sl <- zs[, , t]
      if (is.null(dim(sl))) as.numeric(sl) else rowMeans(sl, na.rm = TRUE)
    }

    trans_draws <- function(zs, t) {
      n_iter <- dim(zs)[1]
      pers <- coln <- numeric(n_iter)
      for (i in seq_len(n_iter)) {
        z0 <- zs[i, , t]
        z1 <- zs[i, , t + 1]
        occ <- sum(z0 == 1, na.rm = TRUE)
        empty <- sum(z0 == 0, na.rm = TRUE)
        pers[i] <- if (occ > 0) sum(z0 == 1 & z1 == 1, na.rm = TRUE) / occ else NA_real_
        coln[i] <- if (empty > 0) sum(z0 == 0 & z1 == 1, na.rm = TRUE) / empty else NA_real_
      }
      list(pers = pers, coln = coln)
    }

    z_occupancy <- function(zs, site_idx = NULL, group_label = "all") {
      zs <- subset_z(zs, site_idx)
      n_sites <- dim(zs)[2]
      n_seasons <- dim(zs)[3]
      season_labs <- if (n_seasons == length(seasons)) seasons else paste0("t", seq_len(n_seasons))
      rows <- lapply(seq_len(n_seasons), function(t) {
        summarise_draws(
          occ_draws(zs, t), group_label, "occupancy_from_z", n_sites,
          season = season_labs[t]
        )
      })
      do.call(rbind, rows)
    }

    z_transitions <- function(zs, site_idx = NULL, group_label = "all", pooled = TRUE) {
      zs <- subset_z(zs, site_idx)
      n_iter <- dim(zs)[1]
      n_seasons <- dim(zs)[3]
      n_sites <- dim(zs)[2]
      season_labs <- if (n_seasons == length(seasons)) seasons else paste0("t", seq_len(n_seasons))
      rate_rows <- function(pers, coln, interval) {
        rbind(
          summarise_draws(pers, group_label, "persistence_from_z", n_sites, interval),
          summarise_draws(coln, group_label, "colonization_from_z", n_sites, interval),
          summarise_draws(1 - pers, group_label, "extinction_from_z", n_sites, interval)
        )
      }
      if (pooled) {
        pers <- coln <- numeric(n_iter)
        for (i in seq_len(n_iter)) {
          stay <- occ <- colon <- empty <- 0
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
        return(rate_rows(pers, coln, "pooled"))
      }
      out <- list()
      for (t in seq_len(n_seasons - 1)) {
        td <- trans_draws(zs, t)
        out[[t]] <- rate_rows(td$pers, td$coln, paste0(season_labs[t], " -> ", season_labs[t + 1]))
      }
      do.call(rbind, out)
    }

    zs <- fit$z.samples
    occ_est <- z_occupancy(zs, NULL, "all")
    persist_est <- z_transitions(zs, NULL, "all", pooled = TRUE)
    persist_interval <- z_transitions(zs, NULL, "all", pooled = FALSE)

    for (lv in c("Grassland", "Agri")) {
      idx <- which(as.character(occ_covs$stratum2) == lv)
      if (length(idx) >= 2) {
        occ_est <- rbind(occ_est, z_occupancy(zs, idx, lv))
        persist_est <- rbind(persist_est, z_transitions(zs, idx, lv, pooled = TRUE))
        persist_interval <- rbind(persist_interval, z_transitions(zs, idx, lv, pooled = FALSE))
      }
    }

    # Expected occupancy from psi.samples when it is also site x season.
    if (!is.null(fit$psi.samples) && length(dim(fit$psi.samples)) == 3) {
      ps <- fit$psi.samples
      psi_occ <- function(ps, site_idx = NULL, group_label = "all") {
        if (!is.null(site_idx)) ps <- ps[, site_idx, , drop = FALSE]
        n_sites <- dim(ps)[2]
        n_seasons <- dim(ps)[3]
        season_labs <- if (n_seasons == length(seasons)) seasons else paste0("t", seq_len(n_seasons))
        rows <- lapply(seq_len(n_seasons), function(t) {
          summarise_draws(
            occ_draws(ps, t), group_label, "occupancy_from_psi", n_sites,
            season = season_labs[t]
          )
        })
        do.call(rbind, rows)
      }
      occ_est <- rbind(occ_est, psi_occ(ps, NULL, "all"))
      for (lv in c("Grassland", "Agri")) {
        idx <- which(as.character(occ_covs$stratum2) == lv)
        if (length(idx) >= 2) occ_est <- rbind(occ_est, psi_occ(ps, idx, lv))
      }
    }

    write.csv(occ_est, file.path(OUTPUT_DIR, "04_occupancy_yearwise.csv"), row.names = FALSE)
    write.csv(persist_interval, file.path(OUTPUT_DIR, "04_persistence_by_interval.csv"),
              row.names = FALSE)
  }

  if (!is.null(fit$gamma.samples)) {
    ga <- as.numeric(fit$gamma.samples)
    gdf <- data.frame(
      group = "all",
      interval = NA_character_,
      season = NA_character_,
      quantity = "colonization",
      mean = mean(ga),
      lcl = as.numeric(quantile(ga, 0.025)),
      ucl = as.numeric(quantile(ga, 0.975)),
      n_sites = length(sites),
      stringsAsFactors = FALSE
    )
    persist_est <- if (is.null(persist_est)) gdf else bind_rows(persist_est, gdf)
  }

  fmt_est <- function(df, extra) {
    paste0(
      "- [", df$group, "] ", extra, df$quantity, ": ",
      round(df$mean, 3), " (",
      round(df$lcl, 3), "\u2013",
      round(df$ucl, 3), "), n_sites=", df$n_sites
    )
  }

  if (!is.null(occ_est)) {
    z_occ <- occ_est[occ_est$quantity == "occupancy_from_z", , drop = FALSE]
    persist_summary <- c(
      persist_summary,
      "## Year-wise occupancy (latent z; denominator for persistence)",
      fmt_est(z_occ, paste0(z_occ$season, " ")),
      "",
      "Year-wise occupancy: `04_occupancy_yearwise.csv`.",
      ""
    )
  }

  if (!is.null(persist_interval)) {
    persist_summary <- c(
      persist_summary,
      "## Transitions by winter pair (occupancy at t → occupancy at t+1)",
      fmt_est(persist_interval, paste0(persist_interval$interval, " ")),
      "",
      "Interval-specific transitions: `04_persistence_by_interval.csv`.",
      ""
    )
  }

  if (!is.null(persist_est)) {
    write.csv(persist_est, file.path(OUTPUT_DIR, "04_persistence_estimates.csv"), row.names = FALSE)
    persist_summary <- c(
      persist_summary,
      "## Pooled transitions: all sites, and Grassland-only vs Agri-only",
      fmt_est(persist_est, ""),
      ""
    )
  } else {
    persist_summary <- c(
      persist_summary,
      "Could not extract persistence; see `04_tPGOcc_components.txt`.",
      ""
    )
  }

  # ---- Posterior checks: R-hat + Freeman-Tukey / chi-squared PPC ------------
  # For tPGOcc, ppcOcc returns fit.y / fit.y.rep as MCMC × primary-period
  # matrices; Bayesian p ≈ 0.5 indicates adequate fit (near 0 or 1 = lack of fit).
  rhat_rows <- list()
  if (!is.null(fit$rhat)) {
    if (!is.null(fit$rhat$beta)) {
      bn <- colnames(fit$beta.samples)
      if (is.null(bn)) bn <- paste0("beta", seq_along(fit$rhat$beta))
      rhat_rows[[length(rhat_rows) + 1]] <- data.frame(
        parameter = bn, group = "beta", rhat = as.numeric(fit$rhat$beta),
        stringsAsFactors = FALSE
      )
    }
    if (!is.null(fit$rhat$alpha)) {
      an <- names(fit$rhat$alpha)
      if (is.null(an)) an <- paste0("alpha", seq_along(fit$rhat$alpha))
      rhat_rows[[length(rhat_rows) + 1]] <- data.frame(
        parameter = an, group = "alpha", rhat = as.numeric(fit$rhat$alpha),
        stringsAsFactors = FALSE
      )
    }
  }
  rhat_tab <- if (length(rhat_rows)) bind_rows(rhat_rows) else data.frame()
  if (nrow(rhat_tab) > 0) {
    rhat_tab$ok_le_1.1 <- rhat_tab$rhat <= 1.1
    write.csv(rhat_tab, file.path(OUTPUT_DIR, "04_persistence_rhat.csv"), row.names = FALSE)
  }

  ppc_one <- function(fit, fit.stat) {
    ppc <- tryCatch(
      ppcOcc(fit, fit.stat = fit.stat, group = 1),
      error = function(e) {
        message("PPC (", fit.stat, ") failed: ", conditionMessage(e))
        NULL
      }
    )
    if (is.null(ppc)) return(NULL)
    # Overall: mean over all MCMC × season cells (matches summary "all combined")
    overall_p <- mean(ppc$fit.y.rep >= ppc$fit.y, na.rm = TRUE)
    season_p <- colMeans(ppc$fit.y.rep >= ppc$fit.y, na.rm = TRUE)
    n_seasons <- length(season_p)
    season_labs <- if (n_seasons == length(WINTER_SEASONS)) {
      WINTER_SEASONS
    } else {
      paste0("t", seq_len(n_seasons))
    }
    bind_rows(
      data.frame(
        fit_stat = fit.stat, scope = "all_seasons", season = NA_character_,
        bayes_p = overall_p, stringsAsFactors = FALSE
      ),
      data.frame(
        fit_stat = fit.stat, scope = "season", season = season_labs,
        bayes_p = as.numeric(season_p), stringsAsFactors = FALSE
      )
    )
  }

  message("Posterior predictive checks (site-grouped)...")
  ppc_tab <- bind_rows(
    ppc_one(fit, "freeman-tukey"),
    ppc_one(fit, "chi-squared")
  )
  if (nrow(ppc_tab) > 0) {
    write.csv(ppc_tab, file.path(OUTPUT_DIR, "04_persistence_ppc.csv"), row.names = FALSE)
  }

  ft_all <- ppc_tab$bayes_p[ppc_tab$fit_stat == "freeman-tukey" & ppc_tab$scope == "all_seasons"][1]
  chi_all <- ppc_tab$bayes_p[ppc_tab$fit_stat == "chi-squared" & ppc_tab$scope == "all_seasons"][1]
  max_rhat <- if (nrow(rhat_tab) > 0) max(rhat_tab$rhat, na.rm = TRUE) else NA_real_
  n_bad_rhat <- if (nrow(rhat_tab) > 0) sum(!rhat_tab$ok_le_1.1, na.rm = TRUE) else NA_integer_

  persist_summary <- c(
    persist_summary,
    "## Posterior checks",
    paste0("- Maximum R-hat: ", round(max_rhat, 3),
           "; parameters > 1.1: ", n_bad_rhat),
    paste0("- Freeman-Tukey PPC Bayesian p-value (site-grouped, all seasons): ",
           round(ft_all, 3)),
    paste0("- Chi-squared PPC Bayesian p-value (site-grouped, all seasons): ",
           round(chi_all, 3))
  )
  ft_seas <- ppc_tab[ppc_tab$fit_stat == "freeman-tukey" & ppc_tab$scope == "season", , drop = FALSE]
  if (nrow(ft_seas) > 0) {
    persist_summary <- c(
      persist_summary,
      paste0("- Freeman-Tukey by winter: ",
             paste0(ft_seas$season, "=", round(ft_seas$bayes_p, 3), collapse = "; "))
    )
  }
  persist_summary <- c(
    persist_summary,
    "",
    "PPC: `04_persistence_ppc.csv`; R-hat: `04_persistence_rhat.csv`."
  )

  saveRDS(fit, file.path(INTERMEDIATE_DIR, "04_best_tPGOcc.rds"))
}

writeLines(persist_summary, file.path(OUTPUT_DIR, "04_persistence_summary.md"))
message("Persistence done.")
