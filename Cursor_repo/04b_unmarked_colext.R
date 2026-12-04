# =============================================================================
# 04b_unmarked_colext.R — multi-season occupancy via unmarked::colext
# =============================================================================
# Same sites / detection histories as 04_persistence.R, but MLE MacKenzie
# colext instead of Bayesian tPGOcc. Competing set: null vs stratum2 on
# initial occupancy; gamma, epsilon, and p are intercept-only (matches 04).
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(unmarked)
})

source("Cursor_repo/config.R")
ensure_dirs()

occ_long <- read.csv(file.path(INTERMEDIATE_DIR, "occupancy_long.csv"), stringsAsFactors = FALSE) %>%
  filter(!is_yearwise_only_site(analysis_site))

sites <- sort(unique(occ_long$analysis_site))
seasons <- WINTER_SEASONS
n_primary <- length(seasons)
max_v <- occ_long %>%
  group_by(analysis_site, Survey_Season) %>%
  summarise(nv = n(), .groups = "drop") %>%
  pull(nv) %>%
  max()

# unmarkedMultFrame wants M x (T*J): seasons stacked left-to-right, J cols each.
y_wide <- matrix(NA_integer_, nrow = length(sites), ncol = n_primary * max_v,
                 dimnames = list(sites, NULL))
for (i in seq_len(nrow(occ_long))) {
  s <- as.character(occ_long$analysis_site[i])
  t_idx <- match(occ_long$Survey_Season[i], seasons)
  v <- occ_long$visit[i]
  if (!is.na(t_idx) && s %in% sites && v >= 1L && v <= max_v) {
    y_wide[s, (t_idx - 1L) * max_v + v] <- occ_long$y[i]
  }
}

site_covs <- occ_long %>%
  select(analysis_site, stratum2) %>%
  distinct() %>%
  filter(analysis_site %in% sites)
site_covs <- site_covs[match(sites, site_covs$analysis_site), , drop = FALSE]
site_covs$stratum2 <- factor(site_covs$stratum2, levels = c("Agri", "Grassland"))
rownames(site_covs) <- sites

umf <- unmarkedMultFrame(
  y = y_wide,
  siteCovs = data.frame(stratum2 = site_covs$stratum2),
  numPrimary = n_primary
)

model_defs <- list(
  null = list(psi = ~ 1, description = "Initial occupancy ~ 1"),
  stratum2 = list(psi = ~ stratum2, description = "Initial occupancy ~ stratum2 (Grassland vs Agri)")
)

fit_colext <- function(psi_formula, label) {
  tryCatch(
    colext(
      psiformula = psi_formula,
      gammaformula = ~ 1,
      epsilonformula = ~ 1,
      pformula = ~ 1,
      data = umf
    ),
    error = function(e) {
      message("colext failed for ", label, ": ", conditionMessage(e))
      NULL
    }
  )
}

# Confidence intervals on the probability scale for intercept-only submodels.
bt_prob <- function(fit, type) {
  bt <- backTransform(fit, type = type)
  ci <- confint(bt)
  c(est = coef(bt), lcl = ci[1], ucl = ci[2])
}

# Initial psi: null = one estimate; stratum2 = Agri (intercept) + Grassland.
initial_psi <- function(fit, model) {
  if (model == "null") {
    x <- bt_prob(fit, "psi")
    return(data.frame(
      model = model, stratum2 = "all",
      psi_mean = unname(x["est"]), psi_lcl = unname(x["lcl"]), psi_ucl = unname(x["ucl"]),
      stringsAsFactors = FALSE
    ))
  }
  pred <- predict(fit, type = "psi",
                  newdata = data.frame(stratum2 = factor(c("Agri", "Grassland"),
                                                         levels = c("Agri", "Grassland"))))
  data.frame(
    model = model,
    stratum2 = c("Agri", "Grassland"),
    psi_mean = pred$Predicted,
    psi_lcl = pred$lower,
    psi_ucl = pred$upper,
    stringsAsFactors = FALSE
  )
}

# Projected year-wise occupancy for a starting psi and shared (phi, gamma).
project_psi <- function(psi0, phi, gamma, n_t) {
  out <- numeric(n_t)
  out[1] <- psi0
  for (t in seq_len(n_t - 1L)) {
    out[t + 1L] <- out[t] * phi + (1 - out[t]) * gamma
  }
  out
}

rows <- list()
fits <- list()
psi_rows <- list()
for (nm in names(model_defs)) {
  message("unmarked colext: ", nm)
  fit <- fit_colext(model_defs[[nm]]$psi, nm)
  fits[[nm]] <- fit
  if (is.null(fit)) {
    rows[[nm]] <- data.frame(
      model = nm, occ_formula = model_defs[[nm]]$description,
      converged = FALSE, AIC = NA_real_, nll = NA_real_, npar = NA_integer_,
      stringsAsFactors = FALSE
    )
    next
  }
  rows[[nm]] <- data.frame(
    model = nm,
    occ_formula = model_defs[[nm]]$description,
    converged = TRUE,
    AIC = fit@AIC,
    nll = fit@negLogLike,
    npar = length(coef(fit)),
    stringsAsFactors = FALSE
  )
  psi_rows[[nm]] <- initial_psi(fit, nm)
}

tab <- bind_rows(rows) %>% filter(converged) %>% arrange(AIC)
if (nrow(tab) > 0) {
  tab$delta_AIC <- tab$AIC - min(tab$AIC)
  complexity <- c(null = 0L, stratum2 = 1L)
  tab$complexity <- complexity[tab$model]
  # Same spirit as 04 WAIC rule: competitive within Δ2, prefer simpler.
  cand <- tab %>% filter(delta_AIC <= 2)
  best <- cand %>% arrange(complexity, AIC) %>% slice(1)
  tab$selected <- tab$model == best$model
} else {
  tab$delta_AIC <- numeric(0)
  tab$complexity <- integer(0)
  tab$selected <- logical(0)
}

best_name <- if (nrow(tab) > 0 && any(tab$selected)) tab$model[tab$selected][1] else NA_character_
fit <- if (!is.na(best_name)) fits[[best_name]] else NULL

write.csv(tab, file.path(OUTPUT_DIR, "04b_colext_model_compare.csv"), row.names = FALSE)

psi_compare <- bind_rows(psi_rows)
if (nrow(psi_compare) > 0) {
  write.csv(psi_compare, file.path(OUTPUT_DIR, "04b_colext_initial_psi.csv"), row.names = FALSE)
}

est_rows <- list()
occ_rows <- list()
cmp_lines <- character()

if (!is.null(fit)) {
  eps <- bt_prob(fit, "ext")
  gam <- bt_prob(fit, "col")
  phi <- c(
    est = 1 - unname(eps["est"]),
    lcl = 1 - unname(eps["ucl"]),
    ucl = 1 - unname(eps["lcl"])
  )
  detp <- bt_prob(fit, "det")

  est_rows <- list(
    data.frame(quantity = "persistence", mean = phi["est"], lcl = phi["lcl"], ucl = phi["ucl"]),
    data.frame(quantity = "colonization", mean = gam["est"], lcl = gam["lcl"], ucl = gam["ucl"]),
    data.frame(quantity = "extinction", mean = eps["est"], lcl = eps["lcl"], ucl = eps["ucl"]),
    data.frame(quantity = "detection", mean = detp["est"], lcl = detp["lcl"], ucl = detp["ucl"])
  )
  est <- bind_rows(est_rows)
  write.csv(est, file.path(OUTPUT_DIR, "04b_colext_estimates.csv"), row.names = FALSE)

  # Overall finite-sample (smoothed) and population (projected) occupancy by year.
  # Slots are 2 x T: rows unoccupied/occupied (use occupied).
  sm_vec <- as.numeric(fit@smoothed.mean["occupied", ])
  pr_vec <- as.numeric(fit@projected.mean["occupied", ])

  occ_rows <- bind_rows(
    data.frame(group = "all", season = seasons, quantity = "occupancy_smoothed",
               mean = sm_vec, stringsAsFactors = FALSE),
    data.frame(group = "all", season = seasons, quantity = "occupancy_projected",
               mean = pr_vec, stringsAsFactors = FALSE)
  )

  # Stratum projected trajectories from stratum2 initial psi + that model's phi/gamma.
  # Reported even when AIC prefers null, so we can line up with 04's stratum2 fit.
  if (!is.null(fits[["stratum2"]])) {
    fit_s <- fits[["stratum2"]]
    eps_s <- bt_prob(fit_s, "ext")
    gam_s <- bt_prob(fit_s, "col")
    phi_s <- 1 - unname(eps_s["est"])
    psi0 <- setNames(psi_compare$psi_mean[psi_compare$model == "stratum2"],
                     psi_compare$stratum2[psi_compare$model == "stratum2"])
    for (g in c("Agri", "Grassland")) {
      traj <- project_psi(psi0[[g]], phi_s, unname(gam_s["est"]), n_primary)
      occ_rows <- bind_rows(
        occ_rows,
        data.frame(group = g, season = seasons, quantity = "occupancy_projected",
                   mean = traj, stringsAsFactors = FALSE)
      )
    }
  }
  write.csv(occ_rows, file.path(OUTPUT_DIR, "04b_colext_occupancy_yearwise.csv"), row.names = FALSE)

  # ---- Side-by-side vs 04_persistence ---------------------------------------
  p04 <- read.csv(file.path(OUTPUT_DIR, "04_persistence_estimates.csv"), stringsAsFactors = FALSE)
  o04 <- read.csv(file.path(OUTPUT_DIR, "04_occupancy_yearwise.csv"), stringsAsFactors = FALSE)
  psi04 <- read.csv(file.path(OUTPUT_DIR, "04_initial_psi_by_model.csv"), stringsAsFactors = FALSE)
  m04 <- read.csv(file.path(OUTPUT_DIR, "04_persistence_model_compare.csv"), stringsAsFactors = FALSE)

  fmt <- function(m, l, u, digits = 3) {
    paste0(round(m, digits), " (", round(l, digits), "–", round(u, digits), ")")
  }

  cmp_lines <- c(
    "# 04b unmarked::colext vs 04 spOccupancy::tPGOcc",
    "",
    paste0("- Sites: ", length(sites), " (same filter as 04; year-only Agri dropped)"),
    paste0("- Seasons: ", paste(seasons, collapse = ", ")),
    paste0("- 04b best (AIC): **", best_name, "**; 04 best (WAIC): **",
           m04$model[m04$selected][1], "**"),
    "",
    "## Model selection",
    "",
    "| Model | 04b AIC (Δ) | 04 WAIC (Δ) |",
    "|---|---:|---:|"
  )
  for (nm in names(model_defs)) {
    a <- tab[tab$model == nm, , drop = FALSE]
    w <- m04[m04$model == nm, , drop = FALSE]
    cmp_lines <- c(cmp_lines, paste0(
      "| ", nm, " | ",
      if (nrow(a)) paste0(round(a$AIC[1], 2), " (", round(a$delta_AIC[1], 2), ")") else "—",
      " | ",
      if (nrow(w)) paste0(round(w$WAIC[1], 2), " (", round(w$delta_WAIC[1], 2), ")") else "—",
      " |"
    ))
  }

  cmp_lines <- c(
    cmp_lines, "",
    "## Initial occupancy",
    "",
    "04b AIC-best is shown for `all` (null). Stratum rows use each package's stratum2 fit",
    "(04 selected stratum2 by WAIC; 04b keeps null as selected but stratum2 is within ΔAIC 2).",
    "",
    "| Stratum | 04b colext | 04 tPGOcc |",
    "|---|---|---|"
  )
  # all: 04b null vs 04 null (04 also has null row)
  b_all <- psi_compare[psi_compare$model == "null" & psi_compare$stratum2 == "all", , drop = FALSE]
  p_all <- psi04[psi04$model == "null" & psi04$stratum2 == "all", , drop = FALSE]
  cmp_lines <- c(cmp_lines, paste0(
    "| all (null model) | ",
    if (nrow(b_all)) fmt(b_all$psi_mean[1], b_all$psi_lcl[1], b_all$psi_ucl[1]) else "—",
    " | ",
    if (nrow(p_all)) fmt(p_all$psi_mean[1], p_all$psi_lcl[1], p_all$psi_ucl[1]) else "—",
    " |"
  ))
  for (st in c("Agri", "Grassland")) {
    b <- psi_compare[psi_compare$model == "stratum2" & psi_compare$stratum2 == st, , drop = FALSE]
    p <- psi04[psi04$model == "stratum2" & psi04$stratum2 == st, , drop = FALSE]
    cmp_lines <- c(cmp_lines, paste0(
      "| ", st, " (stratum2 model) | ",
      if (nrow(b)) fmt(b$psi_mean[1], b$psi_lcl[1], b$psi_ucl[1]) else "—",
      " | ",
      if (nrow(p)) fmt(p$psi_mean[1], p$psi_lcl[1], p$psi_ucl[1]) else "—",
      " |"
    ))
  }

  cmp_lines <- c(
    cmp_lines, "",
    "## Pooled turnover (shared parameters)",
    "",
    "04b: MLE `colext` epsilon/gamma (persistence = 1 − extinction).",
    "04: posterior rates derived from latent `z` (pooled over intervals).",
    "",
    "| Quantity | 04b colext | 04 tPGOcc (all sites, from z) |",
    "|---|---|---|"
  )
  map_q <- c(persistence = "persistence_from_z",
             colonization = "colonization_from_z",
             extinction = "extinction_from_z")
  for (q in names(map_q)) {
    b <- est[est$quantity == q, , drop = FALSE]
    p <- p04[p04$group == "all" & p04$quantity == map_q[[q]] &
               (is.na(p04$interval) | p04$interval == "pooled"), , drop = FALSE]
    cmp_lines <- c(cmp_lines, paste0(
      "| ", q, " | ",
      fmt(b$mean[1], b$lcl[1], b$ucl[1]), " | ",
      if (nrow(p)) fmt(p$mean[1], p$lcl[1], p$ucl[1]) else "—",
      " |"
    ))
  }
  cmp_lines <- c(cmp_lines, paste0(
    "| detection | ", fmt(detp["est"], detp["lcl"], detp["ucl"]), " | (not reported as single p) |"
  ))

  cmp_lines <- c(
    cmp_lines, "",
    "## Year-wise occupancy (all sites)",
    "",
    "04b smoothed ≈ finite-sample occupancy; 04 `occupancy_from_z` is the Bayesian analogue.",
    "",
    "| Season | 04b smoothed | 04 occupancy_from_z |",
    "|---|---|---|"
  )
  for (s in seasons) {
    b <- occ_rows[occ_rows$group == "all" & occ_rows$season == s &
                    occ_rows$quantity == "occupancy_smoothed", , drop = FALSE]
    p <- o04[o04$group == "all" & o04$season == s & o04$quantity == "occupancy_from_z",
             , drop = FALSE]
    cmp_lines <- c(cmp_lines, paste0(
      "| ", s, " | ",
      if (nrow(b)) round(b$mean[1], 3) else "—",
      " | ",
      if (nrow(p)) fmt(p$mean[1], p$lcl[1], p$ucl[1]) else "—",
      " |"
    ))
  }

  if (any(occ_rows$group %in% c("Grassland", "Agri"))) {
    cmp_lines <- c(
      cmp_lines, "",
      "## Year-wise occupancy by stratum (projected)",
      "",
      "04b: recursive ψ_t from stratum2 initial ψ + that model's shared φ/γ (point only).",
      "04: mean latent z by stratum (posterior mean, 95% CrI).",
      "",
      "| Group | Season | 04b projected | 04 occupancy_from_z |",
      "|---|---|---|---|"
    )
    for (g in c("Grassland", "Agri")) {
      for (s in seasons) {
        b <- occ_rows[occ_rows$group == g & occ_rows$season == s &
                        occ_rows$quantity == "occupancy_projected", , drop = FALSE]
        p <- o04[o04$group == g & o04$season == s & o04$quantity == "occupancy_from_z",
                 , drop = FALSE]
        cmp_lines <- c(cmp_lines, paste0(
          "| ", g, " | ", s, " | ",
          if (nrow(b)) round(b$mean[1], 3) else "—", " | ",
          if (nrow(p)) fmt(p$mean[1], p$lcl[1], p$ucl[1]) else "—", " |"
        ))
      }
    }
  }

  cmp_lines <- c(
    cmp_lines, "",
    "## Notes",
    "",
    "- Same 21 sites and y array construction as `04_persistence.R`.",
    "- 04b reports parametric MLE persistence/colonisation; 04 reports z-derived rates",
    "  (this spOccupancy build does not return phi/gamma/epsilon).",
    "- Stratum-specific turnover in 04 is a post-hoc split of shared-parameter z;",
    "  04b keeps gamma/epsilon shared (no stratum on turnover).",
    "",
    "Outputs: `04b_colext_model_compare.csv`, `04b_colext_initial_psi.csv`,",
    "`04b_colext_estimates.csv`, `04b_colext_occupancy_yearwise.csv`."
  )
}

summary_md <- c(
  "# Dynamic occupancy — unmarked::colext (04b)",
  "",
  paste0("- Sites: ", length(sites)),
  paste0("- Seasons: ", paste(seasons, collapse = ", ")),
  paste0("- Best initial-occupancy model (AIC): **", best_name, "**"),
  "",
  "## Model comparison (AIC)",
  "",
  "| Model | Initial occupancy | AIC | delta AIC | Selected |",
  "|---|---|---:|---:|---|"
)
if (nrow(tab) > 0) {
  for (i in seq_len(nrow(tab))) {
    summary_md <- c(summary_md, paste0(
      "| ", tab$model[i], " | ", tab$occ_formula[i], " | ",
      round(tab$AIC[i], 2), " | ", round(tab$delta_AIC[i], 2), " | ",
      if (tab$selected[i]) "yes" else "no", " |"
    ))
  }
}
if (!is.null(fit) && length(est_rows)) {
  est <- bind_rows(est_rows)
  summary_md <- c(summary_md, "", "## Turnover + detection (best model)", "")
  for (i in seq_len(nrow(est))) {
    summary_md <- c(summary_md, paste0(
      "- ", est$quantity[i], ": ", round(est$mean[i], 3),
      " (", round(est$lcl[i], 3), "–", round(est$ucl[i], 3), ")"
    ))
  }
}

writeLines(summary_md, file.path(OUTPUT_DIR, "04b_colext_summary.md"))
if (length(cmp_lines)) {
  writeLines(cmp_lines, file.path(OUTPUT_DIR, "04b_vs_04_persistence.md"))
}
message("04b unmarked colext done.")
