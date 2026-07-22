# =============================================================================
# 01_occupancy_yearwise.R — single-season occupancy (spOccupancy::PGOcc)
# =============================================================================
# Fits occupancy separately for each winter and once on all winters pooled.
# Competing set is deliberately just two models: null (~1) vs stratum2
# (Grassland vs Agri). Model selection uses WAIC (prefer simpler within Δ2).
#
# The headline output is ALWAYS psi_Grassland vs psi_Agri taken from the
# stratum2 fit, even in seasons where WAIC prefers the null — so the grassland/
# agri contrast is reported consistently; the WAIC race is kept alongside for
# transparency in 01_occ_model_compare_*.csv.
# Detection sub-model is intercept-only (~1) throughout.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(spOccupancy)
})

source("Cursor_repo/config.R")
ensure_dirs()

occ_long <- read.csv(file.path(INTERMEDIATE_DIR, "occupancy_long.csv"), stringsAsFactors = FALSE)
site_xy <- read.csv(file.path(INTERMEDIATE_DIR, "site_centroids.csv"), stringsAsFactors = FALSE)

# The two competing occupancy (psi) sub-models.
model_defs <- list(
  null = list(name = "null", formula = ~ 1),
  stratum2 = list(name = "stratum2", formula = ~ stratum2)
)

# Fit one PGOcc model. `y` is a site x visit detection matrix (NA = not surveyed).
fit_pgocc <- function(y, occ_covs, formula, label) {
  # spOccupancy needs categorical covariates as factors.
  for (v in c("stratum2", "stratum_prot", "landcover3")) {
    if (v %in% names(occ_covs)) occ_covs[[v]] <- factor(occ_covs[[v]])
  }
  sp_data <- list(y = y, occ.covs = occ_covs)
  # Initialise latent occupancy z at the observed max per site (1 if ever seen).
  inits <- list(
    alpha = 0,
    beta = 0,
    z = apply(y, 1, function(r) {
      m <- max(r, na.rm = TRUE)
      if (!is.finite(m)) 0 else m
    })
  )
  # Weakly-informative N(0, 2.72) priors on occ (beta) and det (alpha) coeffs.
  # var = 2.72 on the logit scale is the spOccupancy default: roughly flat on
  # the probability scale, avoiding the pile-up at 0/1 that a wider prior gives.
  priors <- list(
    alpha.normal = list(mean = 0, var = 2.72),
    beta.normal = list(mean = 0, var = 2.72)
  )
  out <- tryCatch(
    PGOcc(
      occ.formula = formula,
      det.formula = ~ 1,
      data = sp_data,
      inits = inits,
      n.samples = N_SAMPLES,
      priors = priors,
      n.omp.threads = 1,
      verbose = FALSE,
      n.report = 1000,
      n.burn = N_BURN,
      n.thin = N_THIN,
      n.chains = N_CHAINS
    ),
    error = function(e) {
      message("PGOcc failed for ", label, ": ", conditionMessage(e))
      NULL
    }
  )
  out
}

# Reshape long detection rows into a site x visit matrix; unsurveyed cells stay NA.
build_y_matrix <- function(df) {
  sites <- sort(unique(df$analysis_site))
  max_v <- max(df$visit)
  y <- matrix(NA_integer_, nrow = length(sites), ncol = max_v,
              dimnames = list(sites, paste0("v", seq_len(max_v))))
  for (i in seq_len(nrow(df))) {
    r <- df$analysis_site[i]
    c <- df$visit[i]
    y[r, c] <- df$y[i]
  }
  # Drop visit columns that ended up entirely NA (no site had that many visits).
  keep_col <- colSums(!is.na(y)) > 0
  y[, keep_col, drop = FALSE]
}

# Site covariate frame aligned row-for-row with the y matrix (order = `sites`).
site_cov_for <- function(sites, df) {
  cov <- df %>%
    select(analysis_site, stratum2, stratum_prot, landcover3) %>%
    distinct() %>%
    filter(analysis_site %in% sites) %>%
    as.data.frame()
  cov <- cov[match(sites, cov$analysis_site), , drop = FALSE]
  rownames(cov) <- sites
  cov[, c("stratum2", "stratum_prot", "landcover3"), drop = FALSE]
}

# WAIC for a fit, returning NA instead of erroring on a failed/NULL model.
waic_safe <- function(fit) {
  if (is.null(fit)) return(NA_real_)
  w <- tryCatch(waicOcc(fit), error = function(e) NULL)
  if (is.null(w)) return(NA_real_)
  as.numeric(w["WAIC"])
}

# Freeman-Tukey posterior predictive check, grouping the binary observations by
# site as recommended for occupancy data. The Bayesian p-value is the posterior
# proportion for which replicated discrepancy exceeds observed discrepancy;
# values near 0.5 indicate adequate fit, while values near 0 or 1 flag lack of fit.
ppc_ft_safe <- function(fit) {
  if (is.null(fit)) {
    return(data.frame(
      ppc_ft_bayes_p = NA_real_, ppc_ft_obs_mean = NA_real_,
      ppc_ft_rep_mean = NA_real_
    ))
  }
  ppc <- tryCatch(
    ppcOcc(fit, fit.stat = "freeman-tukey", group = 1),
    error = function(e) {
      message("Freeman-Tukey PPC failed: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(ppc)) {
    return(data.frame(
      ppc_ft_bayes_p = NA_real_, ppc_ft_obs_mean = NA_real_,
      ppc_ft_rep_mean = NA_real_
    ))
  }
  data.frame(
    ppc_ft_bayes_p = mean(ppc$fit.y.rep >= ppc$fit.y, na.rm = TRUE),
    ppc_ft_obs_mean = mean(ppc$fit.y, na.rm = TRUE),
    ppc_ft_rep_mean = mean(ppc$fit.y.rep, na.rm = TRUE)
  )
}

# Expand spOccupancy's parameter-grouped Gelman-Rubin diagnostics into one row
# per monitored parameter. R-hat <= 1.1 is used as the convergence threshold.
rhat_long <- function(fit, season_label, model_name) {
  if (is.null(fit) || is.null(fit$rhat)) return(data.frame())
  rows <- lapply(names(fit$rhat), function(group_name) {
    vals <- unlist(fit$rhat[[group_name]], use.names = TRUE)
    if (length(vals) == 0) return(NULL)
    nm <- names(vals)
    sample_component <- paste0(group_name, ".samples")
    sample_names <- if (!is.null(fit[[sample_component]])) {
      colnames(as.matrix(fit[[sample_component]]))
    } else {
      NULL
    }
    if (!is.null(sample_names) && length(sample_names) == length(vals)) {
      nm <- sample_names
    } else if (is.null(nm) || any(!nzchar(nm))) {
      nm <- seq_along(vals)
    }
    data.frame(
      season = season_label,
      model = model_name,
      parameter_group = group_name,
      parameter = as.character(nm),
      rhat = as.numeric(vals),
      converged_rhat = is.finite(as.numeric(vals)) & as.numeric(vals) <= 1.1,
      stringsAsFactors = FALSE
    )
  })
  bind_rows(rows)
}

# Fit both candidate models for one season and pick the best by WAIC
# (tie-break within Δ2 towards the simpler model). Returns the fits + a table.
run_season <- function(season_label, df) {
  message("Occupancy: ", season_label)
  y <- build_y_matrix(df)
  sites <- rownames(y)
  occ_covs <- site_cov_for(sites, df)

  results <- list()
  fits <- list()
  rhats <- list()
  for (md in model_defs) {
    fit <- fit_pgocc(y, occ_covs, md$formula, paste(season_label, md$name))
    fits[[md$name]] <- fit
    ppc <- ppc_ft_safe(fit)
    rhat <- rhat_long(fit, season_label, md$name)
    rhats[[md$name]] <- rhat
    max_rhat <- if (nrow(rhat) > 0 && any(is.finite(rhat$rhat))) {
      max(rhat$rhat, na.rm = TRUE)
    } else {
      NA_real_
    }
    results[[md$name]] <- data.frame(
      season = season_label,
      model = md$name,
      fit_succeeded = !is.null(fit),
      converged = !is.null(fit) && is.finite(max_rhat) && max_rhat <= 1.1,
      max_rhat = max_rhat,
      n_rhat_over_1.1 = if (nrow(rhat) > 0) {
        sum(is.finite(rhat$rhat) & rhat$rhat > 1.1)
      } else {
        NA_integer_
      },
      ppc_ft_bayes_p = ppc$ppc_ft_bayes_p,
      ppc_ft_obs_mean = ppc$ppc_ft_obs_mean,
      ppc_ft_rep_mean = ppc$ppc_ft_rep_mean,
      WAIC = waic_safe(fit),
      n_sites = nrow(y),
      n_visits_max = ncol(y),
      stringsAsFactors = FALSE
    )
  }
  tab <- bind_rows(results)
  tab <- tab %>%
    filter(converged) %>%
    arrange(WAIC) %>%
    mutate(
      delta_WAIC = WAIC - min(WAIC, na.rm = TRUE),
      selected = FALSE
    )
  if (nrow(tab) > 0) {
    # within 2 of best, prefer fewer params: null < stratum2
    complexity <- c(null = 0, stratum2 = 1)
    cand <- tab %>% filter(delta_WAIC <= 2 | is.na(delta_WAIC))
    if (nrow(cand) == 0) cand <- tab[1, , drop = FALSE]
    cand$complexity <- complexity[cand$model]
    best <- cand %>% arrange(complexity, WAIC) %>% slice(1)
    tab$selected[tab$model == best$model] <- TRUE
  }
  list(
    table = tab, fits = fits, rhat = bind_rows(rhats),
    y = y, occ_covs = occ_covs
  )
}

# Moran's I on the best model's mean psi across sites — a spatial-autocorrelation
# check that occupancy isn't just clustering geographically. Uses a symmetric
# binary weight matrix from the k=4 nearest neighbours (great-circle via lon/lat).
# Observed I near the expected -1/(n-1) => little spatial structure left.
moran_psi <- function(fit, sites, xy) {
  if (is.null(fit) || is.null(fit$psi.samples)) return(NULL)
  psi <- as.numeric(apply(fit$psi.samples, 2, mean))
  names(psi) <- sites
  xy2 <- as.data.frame(xy)
  xy2 <- xy2[match(sites, xy2$analysis_site), ]
  if (any(is.na(xy2$lon))) return(NULL)
  coords <- as.matrix(xy2[, c("lon", "lat")])
  d <- as.matrix(dist(coords))
  diag(d) <- Inf
  n <- nrow(d)
  W <- matrix(0, n, n)
  k <- min(4L, n - 1L)
  for (i in seq_len(n)) {
    nn <- order(d[i, ])[seq_len(k)]
    W[i, nn] <- 1
  }
  W <- (W + t(W)) > 0
  storage.mode(W) <- "numeric"
  # Standard Moran I
  z <- psi - mean(psi)
  den <- sum(z^2)
  if (den == 0) return(data.frame(observed = 0, expected = -1/(n-1), sd = NA, p.value = NA))
  num <- as.numeric(t(z) %*% W %*% z)
  S0 <- sum(W)
  Iobs <- (n / S0) * (num / den)
  Iexp <- -1 / (n - 1)
  data.frame(observed = Iobs, expected = Iexp, sd = NA_real_, p.value = NA_real_)
}

# Mean psi by stratum2 level (Grassland vs Agri), with 95% CI, from the stratum2 fit.
# Draw-level mean psi is averaged across sites within each stratum, then summarised
# over posterior draws — always reported regardless of which model wins WAIC.
# Returns a list: $summary (one row per stratum) and $draws (one row per MCMC draw
# × stratum), used for violin / posterior-density figures.
psi_by_stratum2 <- function(fit, sites, occ_covs) {
  if (is.null(fit) || is.null(fit$psi.samples)) return(NULL)
  s2 <- as.character(occ_covs$stratum2)
  names(s2) <- sites
  levels_present <- intersect(c("Grassland", "Agri"), unique(s2))
  sum_rows <- list()
  draw_rows <- list()
  for (lv in levels_present) {
    idx <- which(s2 == lv)
    if (length(idx) == 0) next
    draw_mean <- if (length(idx) == 1) {
      as.numeric(fit$psi.samples[, idx])
    } else {
      as.numeric(rowMeans(fit$psi.samples[, idx, drop = FALSE]))
    }
    sum_rows[[lv]] <- data.frame(
      stratum2 = lv,
      n_sites = length(idx),
      psi_mean = mean(draw_mean),
      psi_lcl = as.numeric(quantile(draw_mean, 0.025)),
      psi_ucl = as.numeric(quantile(draw_mean, 0.975)),
      stringsAsFactors = FALSE
    )
    draw_rows[[lv]] <- data.frame(
      stratum2 = lv,
      draw = seq_along(draw_mean),
      psi = draw_mean,
      stringsAsFactors = FALSE
    )
  }
  if (length(sum_rows) == 0) return(NULL)
  list(summary = bind_rows(sum_rows), draws = bind_rows(draw_rows))
}

# Posterior contrast ψ_Grassland − ψ_Agri from the same stratum-mean draws.
psi_contrast_draws <- function(draws) {
  if (is.null(draws) || nrow(draws) == 0) return(NULL)
  wide <- draws %>%
    select(draw, stratum2, psi) %>%
    tidyr::pivot_wider(names_from = stratum2, values_from = psi)
  if (!all(c("Grassland", "Agri") %in% names(wide))) return(NULL)
  data.frame(
    draw = wide$draw,
    delta_psi = wide$Grassland - wide$Agri,
    stringsAsFactors = FALSE
  )
}

all_tabs <- list()
all_gvsa <- list()
all_draws <- list()
all_contrast <- list()
all_rhats <- list()
all_summaries <- c(
  "# Occupancy year-wise + pooled",
  "",
  "Competing set: **null vs stratum2** (Grassland vs Agri). Headline result below is",
  "psi_Grassland vs psi_Agri from the stratum2 fit, reported for every winter + pooled",
  "regardless of which model wins WAIC that season; the null/stratum2 WAIC comparison",
  "is kept for transparency in `01_occ_model_compare_*.csv`.",
  ""
)

# --- Year-wise fits ----------------------------------------------------------
for (s in WINTER_SEASONS) {
  df <- occ_long %>% filter(Survey_Season == s)
  if (nrow(df) == 0) next
  res <- run_season(s, df)
  all_tabs[[s]] <- res$table
  all_rhats[[s]] <- res$rhat
  write.csv(res$table, file.path(OUTPUT_DIR, paste0("01_occ_model_compare_", s, ".csv")), row.names = FALSE)
  write.csv(res$rhat, file.path(OUTPUT_DIR, paste0("01_occ_rhat_", s, ".csv")), row.names = FALSE)

  best_name <- res$table$model[res$table$selected][1]
  best_row <- res$table[res$table$selected, , drop = FALSE]
  all_summaries <- c(
    all_summaries,
    paste0("## ", s),
    paste0("- WAIC-best model: **", best_name, "** (WAIC=",
           round(best_row$WAIC[1], 2), ")"),
    paste0("- Freeman-Tukey PPC Bayesian p-value (site-grouped): ",
           round(best_row$ppc_ft_bayes_p[1], 3)),
    paste0("- Maximum R-hat: ", round(best_row$max_rhat[1], 3),
           "; parameters > 1.1: ", best_row$n_rhat_over_1.1[1])
  )

  gvsa_list <- psi_by_stratum2(res$fits[["stratum2"]], rownames(res$y), res$occ_covs)
  if (!is.null(gvsa_list) && nrow(gvsa_list$summary) > 0) {
    gvsa <- gvsa_list$summary
    gvsa$season <- s
    all_gvsa[[s]] <- gvsa
    draws <- gvsa_list$draws
    draws$season <- s
    all_draws[[s]] <- draws
    contrast <- psi_contrast_draws(draws)
    if (!is.null(contrast)) {
      contrast$season <- s
      contrast$p_grass_gt_agri <- mean(contrast$delta_psi > 0)
      all_contrast[[s]] <- contrast
      all_summaries <- c(
        all_summaries,
        sprintf("- P(ψ_Grassland > ψ_Agri | data) = %.3f", contrast$p_grass_gt_agri[1])
      )
    }
    write.csv(gvsa, file.path(OUTPUT_DIR, paste0("01_occ_psi_grassland_agri_", s, ".csv")), row.names = FALSE)
    for (i in seq_len(nrow(gvsa))) {
      all_summaries <- c(
        all_summaries,
        sprintf("- psi_%s: %.3f (%.3f\u2013%.3f), n_sites=%d",
                gvsa$stratum2[i], gvsa$psi_mean[i], gvsa$psi_lcl[i], gvsa$psi_ucl[i], gvsa$n_sites[i])
      )
    }
  }
  all_summaries <- c(all_summaries, "")

  if (!is.null(best_name) && !is.null(res$fits[[best_name]])) {
    mi <- moran_psi(res$fits[[best_name]], rownames(res$y), site_xy)
    if (!is.null(mi)) {
      write.csv(mi, file.path(OUTPUT_DIR, paste0("01_occ_moran_", s, ".csv")), row.names = FALSE)
      all_summaries <- c(
        all_summaries,
        paste0("- Moran I (WAIC-best psi): ", round(mi$observed[1], 3),
               " (p=", signif(mi$p.value[1], 3), ")"),
        ""
      )
    }
    # mean psi by site, from the WAIC-best model (for maps/diagnostics)
    psi <- apply(res$fits[[best_name]]$psi.samples, 2, mean)
    pred <- data.frame(
      analysis_site = rownames(res$y),
      psi = as.numeric(psi),
      res$occ_covs,
      stringsAsFactors = FALSE
    )
    write.csv(pred, file.path(OUTPUT_DIR, paste0("01_occ_psi_", s, ".csv")), row.names = FALSE)
  }
}

# --- Pooled fit --------------------------------------------------------------
# Robustness reference: treat every survey across all winters as a visit to the
# site (renumber visits 1..N per site so seasons stack into one long history).
# Includes season-specific supplemental Agri grids (they appear only in the
# winters they were surveyed; other winters stay NA for those sites).
message("Occupancy: pooled")
pooled <- occ_long %>%
  arrange(analysis_site, Survey_Season, visit) %>%
  group_by(analysis_site) %>%
  mutate(visit = row_number()) %>%
  ungroup()
res_p <- run_season("pooled", pooled)
all_tabs[["pooled"]] <- res_p$table
all_rhats[["pooled"]] <- res_p$rhat
write.csv(res_p$table, file.path(OUTPUT_DIR, "01_occ_model_compare_pooled.csv"), row.names = FALSE)
write.csv(res_p$rhat, file.path(OUTPUT_DIR, "01_occ_rhat_pooled.csv"), row.names = FALSE)
best_p <- res_p$table$model[res_p$table$selected][1]
best_p_row <- res_p$table[res_p$table$selected, , drop = FALSE]

gvsa_p_list <- psi_by_stratum2(res_p$fits[["stratum2"]], rownames(res_p$y), res_p$occ_covs)
all_summaries <- c(
  all_summaries,
  "## pooled",
  paste0("- WAIC-best model: **", best_p, "** (WAIC=",
         round(best_p_row$WAIC[1], 2), ")"),
  paste0("- Freeman-Tukey PPC Bayesian p-value (site-grouped): ",
         round(best_p_row$ppc_ft_bayes_p[1], 3)),
  paste0("- Maximum R-hat: ", round(best_p_row$max_rhat[1], 3),
         "; parameters > 1.1: ", best_p_row$n_rhat_over_1.1[1])
)
if (!is.null(gvsa_p_list) && nrow(gvsa_p_list$summary) > 0) {
  gvsa_p <- gvsa_p_list$summary
  gvsa_p$season <- "pooled"
  all_gvsa[["pooled"]] <- gvsa_p
  draws_p <- gvsa_p_list$draws
  draws_p$season <- "pooled"
  all_draws[["pooled"]] <- draws_p
  contrast_p <- psi_contrast_draws(draws_p)
  if (!is.null(contrast_p)) {
    contrast_p$season <- "pooled"
    contrast_p$p_grass_gt_agri <- mean(contrast_p$delta_psi > 0)
    all_contrast[["pooled"]] <- contrast_p
    all_summaries <- c(
      all_summaries,
      sprintf("- P(ψ_Grassland > ψ_Agri | data) = %.3f", contrast_p$p_grass_gt_agri[1])
    )
  }
  write.csv(gvsa_p, file.path(OUTPUT_DIR, "01_occ_psi_grassland_agri_pooled.csv"), row.names = FALSE)
  for (i in seq_len(nrow(gvsa_p))) {
    all_summaries <- c(
      all_summaries,
      sprintf("- psi_%s: %.3f (%.3f\u2013%.3f), n_sites=%d",
              gvsa_p$stratum2[i], gvsa_p$psi_mean[i], gvsa_p$psi_lcl[i], gvsa_p$psi_ucl[i], gvsa_p$n_sites[i])
    )
  }
}
all_summaries <- c(
  all_summaries,
  "",
  "Pooled is a robustness reference, not a replacement for year-wise results."
)

write.csv(bind_rows(all_tabs), file.path(OUTPUT_DIR, "01_occ_model_compare_all.csv"), row.names = FALSE)
write.csv(bind_rows(all_gvsa), file.path(OUTPUT_DIR, "01_occ_psi_grassland_agri_all.csv"), row.names = FALSE)
write.csv(bind_rows(all_draws), file.path(OUTPUT_DIR, "01_occ_psi_draws_grassland_agri.csv"), row.names = FALSE)
# Contrast summary (one row per season) for quick reporting; full draws kept too.
contrast_all <- bind_rows(all_contrast)
write.csv(contrast_all, file.path(OUTPUT_DIR, "01_occ_psi_contrast_draws.csv"), row.names = FALSE)
if (nrow(contrast_all) > 0) {
  contrast_sum <- contrast_all %>%
    group_by(season) %>%
    summarise(
      delta_mean = mean(delta_psi),
      delta_lcl = as.numeric(quantile(delta_psi, 0.025)),
      delta_ucl = as.numeric(quantile(delta_psi, 0.975)),
      p_grass_gt_agri = mean(delta_psi > 0),
      .groups = "drop"
    )
  write.csv(contrast_sum, file.path(OUTPUT_DIR, "01_occ_psi_contrast_summary.csv"), row.names = FALSE)
}
write.csv(bind_rows(all_rhats), file.path(OUTPUT_DIR, "01_occ_rhat_all.csv"), row.names = FALSE)
writeLines(all_summaries, file.path(OUTPUT_DIR, "01_occupancy_summary.md"))
message("Occupancy done.")
