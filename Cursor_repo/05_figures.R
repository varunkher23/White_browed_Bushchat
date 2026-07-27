# =============================================================================
# 05_figures.R — publication-style figures for the reanalysis
# =============================================================================
# Pure presentation layer: reads the finished CSVs from 01–03b (+ the saved
# pooled detection object) and renders PNGs to outputs/figures/. It performs no
# modelling, so it can be re-run cheaply whenever the upstream outputs change.
# Run AFTER 00–04 + 03b. Requires ggplot2, scales, cowplot, Distance.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
  library(cowplot)
  library(Distance)
})

source("Cursor_repo/config.R")
ensure_dirs()

FIG_DIR <- file.path(OUTPUT_DIR, "figures")
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

# Shared theme / palette -------------------------------------------------------
# One consistent colour per stratum across every figure.
col_g <- "#2E7D32"   # Grassland (green)
col_a <- "#C77800"   # Agri (ochre)
col_all <- "#455A64" # all-sites / neutral

theme_wbb <- function(base_size = 11) {
  theme_classic(base_size = base_size) %+replace%
    theme(
      plot.title = element_text(face = "bold", hjust = 0, margin = margin(b = 6)),
      plot.subtitle = element_text(colour = "grey35", hjust = 0, margin = margin(b = 8)),
      axis.title = element_text(face = "plain"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = rel(0.95)),
      legend.position = "bottom",
      legend.title = element_blank(),
      plot.margin = margin(8, 10, 6, 8)
    )
}

# Tidy season labels for axes: "Winter_2021-2022" -> "2021-2022", "pooled" last.
season_lab <- function(x) {
  x <- as.character(x)
  x <- ifelse(x == "pooled", "Pooled", x)
  x <- gsub("^Winter_", "", x)
  factor(x, levels = c(gsub("^Winter_", "", WINTER_SEASONS), "Pooled"))
}

stratum_cols <- c(Grassland = col_g, Agri = col_a, all = col_all)

# Save helper: consistent size/dpi/white background for every figure.
save_fig <- function(p, name, w = 7, h = 4.5, dpi = 300) {
  path <- file.path(FIG_DIR, name)
  ggsave(path, p, width = w, height = h, dpi = dpi, bg = "white")
  message("Wrote ", path)
  invisible(path)
}

# ---- 1) Occupancy ψ Grassland vs Agri (with 95% CI) -------------------------

psi <- read.csv(file.path(OUTPUT_DIR, "01_occ_psi_grassland_agri_all.csv"),
                stringsAsFactors = FALSE) %>%
  mutate(
    season_f = season_lab(season),
    stratum2 = factor(stratum2, levels = c("Grassland", "Agri"))
  )

p_occ <- ggplot(psi, aes(x = season_f, y = psi_mean, colour = stratum2)) +
  geom_hline(yintercept = 0.5, linetype = "dotted", colour = "grey70") +
  geom_pointrange(
    aes(ymin = psi_lcl, ymax = psi_ucl),
    position = position_dodge(width = 0.45),
    size = 0.45, linewidth = 0.7
  ) +
  scale_colour_manual(values = stratum_cols) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = percent_format(accuracy = 1)) +
  labs(
    title = "Occupancy probability (ψ)",
    subtitle = "Mean ψ ± 95% CrI from the stratum2 PGOcc fit; null vs stratum2 competing set",
    x = NULL, y = "ψ"
  ) +
  theme_wbb()

save_fig(p_occ, "01_occupancy_grassland_agri.png", w = 8, h = 4.5)

# Posterior violin of stratum-mean ψ (full MCMC draws from the stratum2 fit).
# Complements the mean±CrI plot by showing skew and overlap between strata.
psi_draws <- read.csv(file.path(OUTPUT_DIR, "01_occ_psi_draws_grassland_agri.csv"),
                      stringsAsFactors = FALSE) %>%
  mutate(
    season_f = season_lab(season),
    stratum2 = factor(stratum2, levels = c("Grassland", "Agri"))
  )

p_occ_violin <- ggplot(psi_draws, aes(x = season_f, y = psi, fill = stratum2)) +
  geom_hline(yintercept = 0.5, linetype = "dotted", colour = "grey70") +
  geom_violin(
    position = position_dodge(width = 0.7),
    width = 0.65, alpha = 0.85, colour = "grey25", linewidth = 0.3,
    scale = "width", trim = TRUE
  ) +
  stat_summary(
    fun = mean, geom = "point",
    position = position_dodge(width = 0.7),
    size = 1.6, colour = "grey15"
  ) +
  scale_fill_manual(values = stratum_cols) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = percent_format(accuracy = 1)) +
  labs(
    title = "Occupancy posterior distributions (ψ)",
    subtitle = "Violin of stratum-mean ψ MCMC draws from the stratum2 PGOcc fit; points = posterior mean",
    x = NULL, y = "ψ"
  ) +
  theme_wbb()

save_fig(p_occ_violin, "01_occupancy_posterior_violin.png", w = 8.5, h = 4.8)

# Posterior of the Grassland − Agri contrast; P(δ > 0) annotated per season.
contrast <- read.csv(file.path(OUTPUT_DIR, "01_occ_psi_contrast_draws.csv"),
                     stringsAsFactors = FALSE) %>%
  mutate(season_f = season_lab(season))
contrast_lab <- contrast %>%
  group_by(season_f) %>%
  summarise(
    p = mean(delta_psi > 0),
    y = max(delta_psi, na.rm = TRUE) + 0.05,
    .groups = "drop"
  ) %>%
  mutate(label = sprintf("P(δ>0)=%.2f", p))

p_occ_contrast <- ggplot(contrast, aes(x = delta_psi)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.6) +
  geom_density(fill = "#546E7A", colour = NA, alpha = 0.55) +
  geom_text(
    data = contrast_lab, aes(x = Inf, y = Inf, label = label),
    hjust = 1.05, vjust = 1.4, size = 3.1, colour = "grey25", inherit.aes = FALSE
  ) +
  facet_wrap(~ season_f, nrow = 1, scales = "free_y") +
  scale_x_continuous(limits = c(-1, 1), breaks = c(-0.5, 0, 0.5)) +
  labs(
    title = "Posterior contrast: ψ_Grassland − ψ_Agri",
    subtitle = "Positive δ favours higher Grassland occupancy; dashed line at no difference",
    x = expression(delta ~ "=" ~ psi[Grassland] - psi[Agri]),
    y = "Posterior density"
  ) +
  theme_wbb() +
  theme(legend.position = "none")

save_fig(p_occ_contrast, "01_occupancy_posterior_contrast.png", w = 10, h = 3.8)

# ---- 2) Density Grassland vs Agri by winter ---------------------------------

dens <- read.csv(file.path(OUTPUT_DIR, "02_density_grassland_agri_all.csv"),
                 stringsAsFactors = FALSE) %>%
  mutate(
    season_f = season_lab(season),
    stratum2 = factor(stratum2, levels = c("Grassland", "Agri"))
  )

dodge_dens <- position_dodge(width = 0.75)

p_dens <- ggplot(dens, aes(x = season_f, y = density_per_km2, fill = stratum2)) +
  geom_col(position = dodge_dens, width = 0.7, colour = NA) +
  geom_errorbar(
    aes(ymin = density_lcl, ymax = density_ucl),
    position = dodge_dens, width = 0.2, linewidth = 0.5, colour = "grey25"
  ) +
  scale_fill_manual(values = stratum_cols) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(
    title = "WBB density by grassland vs agriculture",
    subtitle = "Shared pooled half-normal detection function (ESW = 46.7 m); D = n / (2 L ESW); bars = 95% CI",
    x = NULL, y = expression(Density~"(birds/"*km^2*")")
  ) +
  theme_wbb()

save_fig(p_dens, "02_density_grassland_agri.png", w = 8, h = 4.5)

# Encounter rate companion (same layout)
p_er <- ggplot(dens, aes(x = season_f, y = ER, fill = stratum2)) +
  geom_col(position = dodge_dens, width = 0.7, colour = NA) +
  geom_errorbar(
    aes(ymin = ER_lcl, ymax = ER_ucl),
    position = dodge_dens, width = 0.2, linewidth = 0.5, colour = "grey25"
  ) +
  scale_fill_manual(values = stratum_cols) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(
    title = "Encounter rate by grassland vs agriculture",
    subtitle = "Individuals per km of transect effort; bars = 95% CI",
    x = NULL, y = "ER (birds / km)"
  ) +
  theme_wbb()

save_fig(p_er, "02_encounter_rate_grassland_agri.png", w = 8, h = 4.5)

# ---- 3) Persistence / colonization / extinction -----------------------------

pers <- read.csv(file.path(OUTPUT_DIR, "04_persistence_estimates.csv"),
                 stringsAsFactors = FALSE) %>%
  filter(group %in% c("Grassland", "Agri")) %>%
  mutate(
    group = factor(group, levels = c("Grassland", "Agri")),
    quantity = factor(
      quantity,
      levels = c("persistence_from_z", "colonization_from_z", "extinction_from_z"),
      labels = c("Persistence", "Colonization", "Extinction")
    )
  )

p_pers <- ggplot(pers, aes(x = quantity, y = mean, colour = group)) +
  geom_hline(yintercept = 0.5, linetype = "dotted", colour = "grey70") +
  geom_pointrange(
    aes(ymin = lcl, ymax = ucl),
    position = position_dodge(width = 0.4),
    size = 0.55, linewidth = 0.8
  ) +
  scale_colour_manual(values = stratum_cols) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = percent_format(accuracy = 1)) +
  labs(
    title = "Multi-season occupancy dynamics",
    subtitle = "Transition rates from latent z (tPGOcc); mean ± 95% CrI by stratum2 site subset",
    x = NULL, y = "Rate"
  ) +
  theme_wbb()

save_fig(p_pers, "04_persistence_grassland_agri.png", w = 7.5, h = 4.5)

# ---- 4) Detection histogram + half-normal curve -----------------------------

wbb_det <- readRDS(file.path(INTERMEDIATE_DIR, "wbb_detections.rds"))
ds_fit <- readRDS(file.path(INTERMEDIATE_DIR, "02_best_ds_pooled.rds"))
esw_meta <- read.csv(file.path(OUTPUT_DIR, "02_ds_pooled_esw.csv"), stringsAsFactors = FALSE)

det_d <- wbb_det %>%
  filter(!is.na(distance), distance >= 0, distance <= DISTANCE_TRUNC_M) %>%
  as.data.frame()

# Half-normal detection function: g(x) = exp(-x^2 / (2 σ^2)).
# We need the scale σ to draw the curve. mrds stores log(σ) as the first fitted
# parameter of an intercept-only half-normal, so exp() recovers σ (in metres).
sigma_m <- tryCatch({
  exp(as.numeric(ds_fit$ddf$par[1]))
}, error = function(e) NA_real_)

x_seq <- seq(0, DISTANCE_TRUNC_M, length.out = 201)
if (is.finite(sigma_m) && sigma_m > 0) {
  g_x <- exp(-(x_seq^2) / (2 * sigma_m^2))
} else {
  # Fallback if the parameter can't be read: recover σ from the reported
  # average detection probability. For a half-normal truncated at w,
  #   average.p = (σ/w) * sqrt(π/2) * erf(w / (σ√2)),
  # with erf(z) = 2*pnorm(z*√2) - 1. Solve that for σ numerically.
  avg_p <- esw_meta$overall_average_p[1]
  w <- DISTANCE_TRUNC_M
  f <- function(s) {
    (s / w) * sqrt(pi / 2) * (2 * pnorm(w / (s * sqrt(2))) - 1) - avg_p
  }
  sigma_m <- tryCatch(uniroot(f, c(1, w * 2))$root, error = function(e) 40)
  g_x <- exp(-(x_seq^2) / (2 * sigma_m^2))
}

# The detection curve g(x) runs 0..1; the histogram is on a count scale. Rescale
# g(x) so its peak (g(0)=1) matches the tallest histogram bar, purely so the
# shape overlays legibly on the counts — this is a visual scaling, not a fit.
binw <- 10
n_det <- nrow(det_d)
curve_df <- data.frame(distance = x_seq, g = g_x)
hist_max <- max(hist(det_d$distance, breaks = seq(0, DISTANCE_TRUNC_M, by = binw),
                     plot = FALSE)$counts)
curve_df$count_scaled <- curve_df$g * hist_max

esw_m <- esw_meta$overall_esw_km[1] * 1000

p_df <- ggplot(det_d, aes(x = distance)) +
  geom_histogram(aes(y = after_stat(count)),
                 breaks = seq(0, DISTANCE_TRUNC_M, by = binw),
                 fill = "#90A4AE", colour = "white", linewidth = 0.3) +
  geom_line(data = curve_df, aes(x = distance, y = count_scaled),
            colour = "#1565C0", linewidth = 1.1, inherit.aes = FALSE) +
  geom_vline(xintercept = esw_m, linetype = "dashed", colour = "#C62828", linewidth = 0.7) +
  annotate(
    "text", x = esw_m + 2, y = hist_max * 0.92, hjust = 0, size = 3.2, colour = "#C62828",
    label = sprintf("ESW = %.1f m\naverage.p = %.2f", esw_m, esw_meta$overall_average_p[1])
  ) +
  scale_x_continuous(limits = c(0, DISTANCE_TRUNC_M),
                     breaks = seq(0, DISTANCE_TRUNC_M, 20)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(
    title = "Pooled detection function (half-normal, null)",
    subtitle = sprintf(
      "n = %d detections ≤ %d m; selected among year × stratum2 candidates by AIC",
      n_det, DISTANCE_TRUNC_M
    ),
    x = "Perpendicular distance (m)", y = "Number of detections"
  ) +
  theme_wbb()

save_fig(p_df, "02_detection_function.png", w = 7.5, h = 4.5)

# ---- 5) Habitat-driver model comparison (PA AICc) ---------------------------

hab_pa <- read.csv(file.path(OUTPUT_DIR, "03_habitat_PA_models.csv"),
                   stringsAsFactors = FALSE) %>%
  arrange(AICc) %>%
  mutate(
    model = factor(model, levels = rev(model)),
    label = ifelse(selected, "selected", "candidate")
  )

p_hab <- ggplot(hab_pa, aes(x = delta_AICc, y = model, fill = selected)) +
  geom_col(width = 0.7, colour = NA) +
  geom_vline(xintercept = 2, linetype = "dashed", colour = "grey50") +
  scale_fill_manual(values = c(`TRUE` = "#1565C0", `FALSE` = "#B0BEC5"), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(
    title = "Habitat drivers — PA model comparison",
    subtitle = "Pooled winters, binomial GLMM (1|year); null / stratum2 / stratum_prot / landcover3",
    x = "ΔAICc", y = NULL
  ) +
  theme_wbb() +
  theme(legend.position = "none")

save_fig(p_hab, "03_habitat_PA_model_compare.png", w = 7, h = 4.2)

hab_er <- read.csv(file.path(OUTPUT_DIR, "03_habitat_ER_models.csv"),
                   stringsAsFactors = FALSE) %>%
  arrange(AICc) %>%
  mutate(model = factor(model, levels = rev(model)))

p_hab_er <- ggplot(hab_er, aes(x = delta_AICc, y = model, fill = selected)) +
  geom_col(width = 0.7, colour = NA) +
  geom_vline(xintercept = 2, linetype = "dashed", colour = "grey50") +
  scale_fill_manual(values = c(`TRUE` = "#1565C0", `FALSE` = "#B0BEC5"), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(
    title = "Habitat drivers — ER model comparison",
    subtitle = "Pooled winters, Poisson GLMM (1|year) + effort offset; ΔAICc ≤ 2 dashed",
    x = "ΔAICc", y = NULL
  ) +
  theme_wbb() +
  theme(legend.position = "none")

save_fig(p_hab_er, "03_habitat_ER_model_compare.png", w = 7, h = 4.2)

# ---- 6) Vegetation PCA loadings + PA model compare --------------------------

loadings <- read.csv(file.path(OUTPUT_DIR, "03b_vegetation_pca_loadings.csv"),
                     stringsAsFactors = FALSE) %>%
  filter(variable != "variance_explained") %>%
  pivot_longer(cols = starts_with("PC"), names_to = "PC", values_to = "loading") %>%
  filter(PC %in% c("PC1", "PC2"))

var_exp <- read.csv(file.path(OUTPUT_DIR, "03b_vegetation_pca_loadings.csv"),
                    stringsAsFactors = FALSE) %>%
  filter(variable == "variance_explained")

pc1_lab <- sprintf("PC1 (%.0f%%)", 100 * var_exp$PC1[1])
pc2_lab <- sprintf("PC2 (%.0f%%)", 100 * var_exp$PC2[1])

p_pca <- ggplot(loadings, aes(x = reorder(variable, loading), y = loading, fill = PC)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_col(position = position_dodge(width = 0.75), width = 0.7, colour = NA) +
  coord_flip() +
  scale_fill_manual(
    values = c(PC1 = "#1565C0", PC2 = "#00897B"),
    labels = c(PC1 = pc1_lab, PC2 = pc2_lab)
  ) +
  labs(
    title = "Vegetation PCA loadings",
    subtitle = "PC1 contrasts trees (+) vs shrubs (−); used because |r|>0.6 / VIF triggered PCA",
    x = NULL, y = "Loading"
  ) +
  theme_wbb()

save_fig(p_pca, "03b_vegetation_pca_loadings.png", w = 7.5, h = 4.5)

veg_pa <- read.csv(file.path(OUTPUT_DIR, "03b_vegetation_PA_models.csv"),
                   stringsAsFactors = FALSE) %>%
  arrange(AICc) %>%
  mutate(model = factor(model, levels = rev(model)))

p_veg <- ggplot(veg_pa, aes(x = delta_AICc, y = model, fill = selected)) +
  geom_col(width = 0.7, colour = NA) +
  geom_vline(xintercept = 2, linetype = "dashed", colour = "grey50") +
  scale_fill_manual(values = c(`TRUE` = "#1565C0", `FALSE` = "#B0BEC5"), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(
    title = "Vegetation drivers — PA model comparison",
    subtitle = "PCA predictors (PC1 / PC1+PC2) vs grass_cover_frac; ΔAICc ≤ 2 dashed",
    x = "ΔAICc", y = NULL
  ) +
  theme_wbb() +
  theme(legend.position = "none")

save_fig(p_veg, "03b_vegetation_PA_model_compare.png", w = 7, h = 3.8)

# ---- 7) Combined summary panel ----------------------------------------------
# Stack the three headline results (occupancy / density / persistence) into one
# tall figure for the thesis; individual legends dropped in favour of panel A's.

p_combo <- plot_grid(
  p_occ + theme(legend.position = "none"),
  p_dens + theme(legend.position = "none"),
  p_pers,
  ncol = 1, align = "v", axis = "lr",
  rel_heights = c(1, 1, 1.05),
  labels = c("A", "B", "C"), label_fontface = "bold", label_size = 12
)

save_fig(p_combo, "00_summary_grassland_agri.png", w = 8, h = 11)

# Index markdown --------------------------------------------------------------
idx <- c(
  "# Figures",
  "",
  "Generated by `05_figures.R`. All PNGs are 300 dpi.",
  "",
  "| File | Content |",
  "|---|---|",
  "| `00_summary_grassland_agri.png` | Stacked panel: occupancy, density, persistence |",
  "| `01_occupancy_grassland_agri.png` | ψ ± 95% CrI by winter (Grassland vs Agri) |",
  "| `01_occupancy_posterior_violin.png` | Violin of stratum-mean ψ posterior draws |",
  "| `01_occupancy_posterior_contrast.png` | Posterior of ψ_Grassland − ψ_Agri by winter |",
  "| `02_density_grassland_agri.png` | Density bars by winter (Grassland vs Agri) |",
  "| `02_encounter_rate_grassland_agri.png` | Encounter rate bars by winter |",
  "| `02_detection_function.png` | Distance histogram + half-normal DF + ESW |",
  "| `03_habitat_PA_model_compare.png` | Habitat PA ΔAICc ranking |",
  "| `03_habitat_ER_model_compare.png` | Habitat ER ΔAICc ranking |",
  "| `03b_vegetation_pca_loadings.png` | PC1/PC2 loadings |",
  "| `03b_vegetation_PA_model_compare.png` | Vegetation PA ΔAICc ranking |",
  "| `04_persistence_grassland_agri.png` | Persistence / colonization / extinction |",
  ""
)
writeLines(idx, file.path(FIG_DIR, "README.md"))
message("Figures done → ", FIG_DIR)
