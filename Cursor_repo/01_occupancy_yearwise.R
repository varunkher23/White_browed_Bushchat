# =============================================================================
# 01_occupancy_yearwise.R — unmarked::occu by winter (+ pooled)
# =============================================================================
# Fit null vs stratum2 (detection ~ 1). AIC picks best; prefer null if Δ≤2.
# Headline Grassland/Agri ψ always from the stratum2 fit (what the figures use).
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(unmarked)
})

source("Cursor_repo/config.R")
ensure_dirs()

occ_long <- read.csv(file.path(INTERMEDIATE_DIR, "occupancy_long.csv"),
                     stringsAsFactors = FALSE)
N_DRAWS <- 2000L
nd <- data.frame(stratum2 = factor(c("Agri", "Grassland"),
                                   levels = c("Agri", "Grassland")))

y_matrix <- function(df) {
  sites <- sort(unique(df$analysis_site))
  y <- matrix(NA_integer_, length(sites), max(df$visit), dimnames = list(sites, NULL))
  for (i in seq_len(nrow(df))) y[df$analysis_site[i], df$visit[i]] <- df$y[i]
  y[, colSums(!is.na(y)) > 0, drop = FALSE]
}

site_covs <- function(sites, df) {
  cov <- df %>%
    distinct(analysis_site, stratum2) %>%
    filter(analysis_site %in% sites)
  cov <- cov[match(sites, cov$analysis_site), , drop = FALSE]
  data.frame(stratum2 = factor(cov$stratum2, levels = c("Agri", "Grassland")))
}

fit_pair <- function(y, covs) {
  umf <- unmarkedFrameOccu(y = y, siteCovs = covs)
  list(
    null = occu(~ 1 ~ 1, data = umf),
    stratum2 = occu(~ 1 ~ stratum2, data = umf)
  )
}

pick_best <- function(fits) {
  aic <- sapply(fits, function(f) f@AIC)
  delta <- aic - min(aic)
  if (delta[["null"]] <= 2) "null" else names(which.min(aic))
}

# Stratum ψ + asymptotic draws (for violin / contrast figures).
psi_stratum <- function(fit, covs, season) {
  pred <- predict(fit, type = "state", newdata = nd)
  n <- c(Agri = sum(covs$stratum2 == "Agri"),
         Grassland = sum(covs$stratum2 == "Grassland"))
  summary <- data.frame(
    stratum2 = c("Agri", "Grassland"),
    n_sites = as.integer(n[c("Agri", "Grassland")]),
    psi_mean = pred$Predicted,
    psi_lcl = pred$lower,
    psi_ucl = pred$upper,
    season = season,
    stringsAsFactors = FALSE
  )

  # ponytail: MVN on logit coefs; diag fallback if vcov is singular
  cf <- coef(fit, type = "state")
  V <- as.matrix(vcov(fit, type = "state"))
  if (any(!is.finite(V)) || min(eigen(V, only.values = TRUE)$values) <= 0) {
    V <- diag(pmax(diag(V), 1e-8), length(cf))
  }
  b <- sweep(matrix(rnorm(N_DRAWS * length(cf)), N_DRAWS) %*% chol(V), 2, cf, `+`)
  psi_a <- plogis(b[, 1])
  psi_g <- plogis(b[, 1] + b[, 2])

  list(
    summary = summary,
    draws = data.frame(
      season = season,
      stratum2 = rep(c("Agri", "Grassland"), each = N_DRAWS),
      draw = rep(seq_len(N_DRAWS), 2),
      psi = c(psi_a, psi_g),
      stringsAsFactors = FALSE
    ),
    contrast = data.frame(
      season = season,
      draw = seq_len(N_DRAWS),
      delta_psi = psi_g - psi_a,
      p_grass_gt_agri = mean(psi_g > psi_a),
      stringsAsFactors = FALSE
    )
  )
}

run_season <- function(season, df) {
  message("Occupancy: ", season)
  y <- y_matrix(df)
  covs <- site_covs(rownames(y), df)
  fits <- fit_pair(y, covs)
  best <- pick_best(fits)
  tab <- data.frame(
    season = season,
    model = names(fits),
    AIC = unname(sapply(fits, function(f) f@AIC)),
    n_sites = nrow(y),
    stringsAsFactors = FALSE
  )
  tab$delta_AIC <- tab$AIC - min(tab$AIC)
  tab$selected <- tab$model == best
  list(tab = tab, psi = psi_stratum(fits$stratum2, covs, season))
}

season_dfs <- setNames(
  lapply(WINTER_SEASONS, function(s) filter(occ_long, Survey_Season == s)),
  WINTER_SEASONS
)
season_dfs$pooled <- occ_long %>%
  arrange(analysis_site, Survey_Season, visit) %>%
  group_by(analysis_site) %>%
  mutate(visit = row_number()) %>%
  ungroup()

tabs <- list(); psis <- list(); draws <- list(); contrasts <- list()
lines <- c(
  "# Occupancy (unmarked::occu)",
  "",
  "Null vs stratum2; AIC (prefer null if Δ≤2).",
  "Reported ψ always from the **stratum2** fit.",
  ""
)

for (s in names(season_dfs)) {
  res <- run_season(s, season_dfs[[s]])
  tabs[[s]] <- res$tab
  psis[[s]] <- res$psi$summary
  draws[[s]] <- res$psi$draws
  contrasts[[s]] <- res$psi$contrast

  write.csv(res$tab, file.path(OUTPUT_DIR, paste0("01_occ_model_compare_", s, ".csv")),
            row.names = FALSE)
  write.csv(res$psi$summary,
            file.path(OUTPUT_DIR, paste0("01_occ_psi_grassland_agri_", s, ".csv")),
            row.names = FALSE)

  best <- res$tab$model[res$tab$selected][1]
  lines <- c(
    lines,
    paste0("## ", s),
    paste0("- AIC-best: **", best, "** (AIC=",
           round(res$tab$AIC[res$tab$selected][1], 2), ")"),
    sprintf("- P(ψ_Grassland > ψ_Agri) = %.3f", res$psi$contrast$p_grass_gt_agri[1]),
    sprintf("- psi_%s: %.3f (%.3f–%.3f), n=%d",
            res$psi$summary$stratum2, res$psi$summary$psi_mean,
            res$psi$summary$psi_lcl, res$psi$summary$psi_ucl,
            res$psi$summary$n_sites),
    ""
  )
}

write.csv(bind_rows(tabs), file.path(OUTPUT_DIR, "01_occ_model_compare_all.csv"),
          row.names = FALSE)
write.csv(bind_rows(psis), file.path(OUTPUT_DIR, "01_occ_psi_grassland_agri_all.csv"),
          row.names = FALSE)
write.csv(bind_rows(draws), file.path(OUTPUT_DIR, "01_occ_psi_draws_grassland_agri.csv"),
          row.names = FALSE)
contrast_all <- bind_rows(contrasts)
write.csv(contrast_all, file.path(OUTPUT_DIR, "01_occ_psi_contrast_draws.csv"),
          row.names = FALSE)
write.csv(
  contrast_all %>%
    group_by(season) %>%
    summarise(
      delta_mean = mean(delta_psi),
      delta_lcl = as.numeric(quantile(delta_psi, 0.025)),
      delta_ucl = as.numeric(quantile(delta_psi, 0.975)),
      p_grass_gt_agri = mean(delta_psi > 0),
      .groups = "drop"
    ),
  file.path(OUTPUT_DIR, "01_occ_psi_contrast_summary.csv"),
  row.names = FALSE
)
writeLines(lines, file.path(OUTPUT_DIR, "01_occupancy_summary.md"))
message("Occupancy done.")
