# =============================================================================
# 04_persistence.R — unmarked::colext (multi-season occupancy)
# =============================================================================
# Three models, pick by AIC:
#   shared_null      — ψ~1, γ~1, ε~1
#   shared_stratum   — ψ~stratum2, γ~1, ε~1
#   stratum_turnover — ψ~stratum2, γ~stratum2, ε~stratum2
# All reported rates come from the single AIC-best model (no mixing).
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(unmarked)
})

source("Cursor_repo/config.R")
ensure_dirs()

occ <- read.csv(file.path(INTERMEDIATE_DIR, "occupancy_long.csv"),
                stringsAsFactors = FALSE) %>%
  filter(!is_yearwise_only_site(analysis_site))

sites <- sort(unique(occ$analysis_site))
seasons <- WINTER_SEASONS
n_primary <- length(seasons)
n_secondary <- max(count(occ, analysis_site, Survey_Season)$n)

# unmarked wants M × (seasons × visits): seasons side-by-side.
y <- matrix(NA_integer_, length(sites), n_primary * n_secondary,
            dimnames = list(sites, NULL))
for (i in seq_len(nrow(occ))) {
  s <- as.character(occ$analysis_site[i])
  t <- match(occ$Survey_Season[i], seasons)
  v <- occ$visit[i]
  if (!is.na(t) && v <= n_secondary) {
    y[s, (t - 1L) * n_secondary + v] <- occ$y[i]
  }
}

covs <- occ %>% distinct(analysis_site, stratum2)
covs <- covs[match(sites, covs$analysis_site), , drop = FALSE]
covs$stratum2 <- factor(covs$stratum2, levels = c("Agri", "Grassland"))
n_g <- c(Agri = sum(covs$stratum2 == "Agri"),
         Grassland = sum(covs$stratum2 == "Grassland"))

umf <- unmarkedMultFrame(
  y = y,
  siteCovs = data.frame(stratum2 = covs$stratum2),
  numPrimary = n_primary
)
nd <- data.frame(stratum2 = factor(c("Agri", "Grassland"),
                                   levels = c("Agri", "Grassland")))

models <- list(
  shared_null = list(psi = ~ 1, gamma = ~ 1, epsilon = ~ 1),
  shared_stratum = list(psi = ~ stratum2, gamma = ~ 1, epsilon = ~ 1),
  stratum_turnover = list(psi = ~ stratum2, gamma = ~ stratum2, epsilon = ~ stratum2)
)

fits <- lapply(names(models), function(nm) {
  message("colext: ", nm)
  m <- models[[nm]]
  colext(m$psi, m$gamma, m$epsilon, ~ 1, data = umf)
})
names(fits) <- names(models)

tab <- data.frame(
  model = names(fits),
  AIC = sapply(fits, function(f) f@AIC),
  stringsAsFactors = FALSE
)
tab <- tab[order(tab$AIC), ]
tab$delta_AIC <- tab$AIC - tab$AIC[1]
tab$selected <- tab$model == tab$model[1]
best_name <- tab$model[1]
best <- fits[[best_name]]
message("AIC-best: ", best_name)

# --- estimates from the ONE best model ---------------------------------------
ext <- predict(best, type = "ext", newdata = nd)
col <- predict(best, type = "col", newdata = nd)
psi <- predict(best, type = "psi", newdata = nd)
det <- backTransform(best, type = "det")
det_ci <- confint(det)

# figure still expects *_from_z names
est <- bind_rows(
  data.frame(
    group = as.character(nd$stratum2),
    quantity = "persistence_from_z",
    mean = 1 - ext$Predicted, lcl = 1 - ext$upper, ucl = 1 - ext$lower,
    n_sites = as.integer(n_g[as.character(nd$stratum2)])
  ),
  data.frame(
    group = as.character(nd$stratum2),
    quantity = "colonization_from_z",
    mean = col$Predicted, lcl = col$lower, ucl = col$upper,
    n_sites = as.integer(n_g[as.character(nd$stratum2)])
  ),
  data.frame(
    group = as.character(nd$stratum2),
    quantity = "extinction_from_z",
    mean = ext$Predicted, lcl = ext$lower, ucl = ext$upper,
    n_sites = as.integer(n_g[as.character(nd$stratum2)])
  )
)
est$interval <- "pooled"
est$season <- NA_character_
est$model <- best_name
# ponytail: figures only need Grassland/Agri; skip a separate "all" mix

# Bootstrap SEs for smoothed year × stratum occupancy (unmarked needs nonparboot).
# smoothed(fit, mean=FALSE): [state × year × site]; state 2 = occupied.
N_BOOT <- 200L
message("nonparboot B=", N_BOOT, " for smoothed occupancy CIs …")
best <- nonparboot(best, B = N_BOOT)
stratum_vec <- as.character(covs$stratum2)
groups <- c("all", "Agri", "Grassland")
group_idx <- list(
  all = seq_along(sites),
  Agri = which(stratum_vec == "Agri"),
  Grassland = which(stratum_vec == "Grassland")
)
# Point: occupied state is row 2 → year × site matrix; mean over sites in group
occ_arr <- smoothed(best, mean = FALSE)[2L, , , drop = TRUE]
# Bootstrap: each replicate → same group means → SE
n_bs <- length(best@bootstrapSamples)
boot_mat <- array(NA_real_, dim = c(n_bs, n_primary, length(groups)),
                  dimnames = list(NULL, seasons, groups))
for (b in seq_len(n_bs)) {
  bb <- smoothed(best@bootstrapSamples[[b]], mean = FALSE)[2L, , , drop = TRUE]
  for (g in groups) {
    boot_mat[b, , g] <- rowMeans(bb[, group_idx[[g]], drop = FALSE])
  }
}
occ_year <- do.call(rbind, lapply(groups, function(g) {
  m <- as.numeric(rowMeans(occ_arr[, group_idx[[g]], drop = FALSE]))
  se <- apply(boot_mat[, , g, drop = FALSE], 2L, sd, na.rm = TRUE)
  data.frame(
    group = g,
    season = seasons,
    quantity = "occupancy_smoothed",
    mean = m,
    se = as.numeric(se),
    # ponytail: normal approx on probability scale; clip to [0,1]
    lcl = pmax(0, m - 1.96 * se),
    ucl = pmin(1, m + 1.96 * se),
    n_sites = length(group_idx[[g]]),
    model = best_name,
    stringsAsFactors = FALSE
  )
}))

psi0 <- data.frame(
  model = best_name,
  stratum2 = c("Agri", "Grassland"),
  psi_mean = psi$Predicted,
  psi_lcl = psi$lower,
  psi_ucl = psi$upper,
  stringsAsFactors = FALSE
)

write.csv(tab, file.path(OUTPUT_DIR, "04_persistence_model_compare.csv"), row.names = FALSE)
write.csv(est, file.path(OUTPUT_DIR, "04_persistence_estimates.csv"), row.names = FALSE)
write.csv(occ_year, file.path(OUTPUT_DIR, "04_occupancy_yearwise.csv"), row.names = FALSE)
write.csv(psi0, file.path(OUTPUT_DIR, "04_initial_psi_by_model.csv"), row.names = FALSE)

fmt <- function(m, l, u) {
  if (is.na(l)) sprintf("%.3f", m) else sprintf("%.3f (%.3f–%.3f)", m, l, u)
}
lines <- c(
  "# Persistence (unmarked::colext)",
  "",
  paste0("- Sites: ", length(sites)),
  paste0("- AIC-best model: **", best_name, "**"),
  paste0("- Detection: ", fmt(coef(det), det_ci[1], det_ci[2])),
  "",
  "## AIC",
  "",
  "| Model | AIC | delta | Selected |",
  "|---|---:|---:|---|"
)
for (i in seq_len(nrow(tab))) {
  lines <- c(lines, paste0(
    "| ", tab$model[i], " | ", round(tab$AIC[i], 2), " | ",
    round(tab$delta_AIC[i], 2), " | ", if (tab$selected[i]) "yes" else "no", " |"
  ))
}
lines <- c(lines, "", "## Initial ψ", "")
for (i in seq_len(nrow(psi0))) {
  lines <- c(lines, paste0(
    "- ", psi0$stratum2[i], ": ", fmt(psi0$psi_mean[i], psi0$psi_lcl[i], psi0$psi_ucl[i])
  ))
}
lines <- c(lines, "", "## Turnover (from AIC-best model)", "")
for (i in seq_len(nrow(est))) {
  lines <- c(lines, paste0(
    "- [", est$group[i], "] ", gsub("_from_z", "", est$quantity[i]), ": ",
    fmt(est$mean[i], est$lcl[i], est$ucl[i]), " (n=", est$n_sites[i], ")"
  ))
}
lines <- c(
  lines, "",
  paste0("## Year-wise occupancy by stratum (smoothed; ", N_BOOT, " nonparametric bootstrap CIs)"),
  ""
)
for (g in groups) {
  sub <- occ_year[occ_year$group == g, , drop = FALSE]
  lines <- c(lines, paste0("### ", g, " (n=", sub$n_sites[1], ")"),
             paste0("- ", sub$season, ": ",
                    mapply(fmt, sub$mean, sub$lcl, sub$ucl)), "")
}
lines <- c(
  lines,
  "Note: if AIC picks stratum_turnover, Agri extinction can sit on the boundary — check SEs."
)
writeLines(lines, file.path(OUTPUT_DIR, "04_persistence_summary.md"))
message("Persistence done (", best_name, ").")
