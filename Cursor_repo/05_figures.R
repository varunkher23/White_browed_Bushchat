# =============================================================================
# 05_figures.R — publication figures from 01–04 / 03b CSVs
# =============================================================================
# Presentation only. Run after 00–04 + 03b.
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

col_g <- "#2E7D32"
col_a <- "#C77800"
col_all <- "#455A64"
stratum_cols <- c(Grassland = col_g, Agri = col_a, all = col_all)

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

season_lab <- function(x) {
  x <- ifelse(as.character(x) == "pooled", "Pooled", gsub("^Winter_", "", as.character(x)))
  factor(x, levels = c(gsub("^Winter_", "", WINTER_SEASONS), "Pooled"))
}

save_fig <- function(p, name, w = 7, h = 4.5, dpi = 300) {
  path <- file.path(FIG_DIR, name)
  ggsave(path, p, width = w, height = h, dpi = dpi, bg = "white")
  message("Wrote ", path)
  invisible(path)
}

# Shared ΔAICc bar chart used by 03 / 03b
aicc_bars <- function(csv, title, subtitle, outfile, h = 4.2) {
  d <- read.csv(csv, stringsAsFactors = FALSE) %>%
    arrange(AICc) %>%
    mutate(model = factor(model, levels = rev(model)))
  p <- ggplot(d, aes(x = delta_AICc, y = model, fill = selected)) +
    geom_col(width = 0.7, colour = NA) +
    geom_vline(xintercept = 2, linetype = "dashed", colour = "grey50") +
    scale_fill_manual(values = c(`TRUE` = "#1565C0", `FALSE` = "#B0BEC5"), guide = "none") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.06))) +
    labs(title = title, subtitle = subtitle, x = "ΔAICc", y = NULL) +
    theme_wbb() + theme(legend.position = "none")
  save_fig(p, outfile, w = 7, h = h)
  p
}

# ---- 1) Occupancy -----------------------------------------------------------
psi <- read.csv(file.path(OUTPUT_DIR, "01_occ_psi_grassland_agri_all.csv"),
                stringsAsFactors = FALSE) %>%
  mutate(season_f = season_lab(season),
         stratum2 = factor(stratum2, levels = c("Grassland", "Agri")))

p_occ <- ggplot(psi, aes(x = season_f, y = psi_mean, colour = stratum2)) +
  geom_hline(yintercept = 0.5, linetype = "dotted", colour = "grey70") +
  geom_pointrange(aes(ymin = psi_lcl, ymax = psi_ucl),
                  position = position_dodge(width = 0.45), size = 0.45, linewidth = 0.7) +
  scale_colour_manual(values = stratum_cols) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = percent_format(accuracy = 1)) +
  labs(title = "Occupancy probability (ψ)",
       subtitle = "Mean ψ ± 95% CI from stratum2 unmarked::occu",
       x = NULL, y = "ψ") +
  theme_wbb()
save_fig(p_occ, "01_occupancy_grassland_agri.png", w = 8, h = 4.5)

psi_draws <- read.csv(file.path(OUTPUT_DIR, "01_occ_psi_draws_grassland_agri.csv"),
                      stringsAsFactors = FALSE) %>%
  mutate(season_f = season_lab(season),
         stratum2 = factor(stratum2, levels = c("Grassland", "Agri")))

p_occ_violin <- ggplot(psi_draws, aes(x = season_f, y = psi, fill = stratum2)) +
  geom_hline(yintercept = 0.5, linetype = "dotted", colour = "grey70") +
  geom_violin(position = position_dodge(width = 0.7), width = 0.65,
              alpha = 0.85, colour = "grey25", linewidth = 0.3,
              scale = "width", trim = TRUE) +
  stat_summary(fun = mean, geom = "point", position = position_dodge(width = 0.7),
               size = 1.6, colour = "grey15") +
  scale_fill_manual(values = stratum_cols) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = percent_format(accuracy = 1)) +
  labs(title = "Occupancy uncertainty (ψ)",
       subtitle = "Asymptotic stratum ψ draws; points = mean",
       x = NULL, y = "ψ") +
  theme_wbb()
save_fig(p_occ_violin, "01_occupancy_posterior_violin.png", w = 8.5, h = 4.8)

contrast <- read.csv(file.path(OUTPUT_DIR, "01_occ_psi_contrast_draws.csv"),
                     stringsAsFactors = FALSE) %>%
  mutate(season_f = season_lab(season))
contrast_lab <- contrast %>%
  group_by(season_f) %>%
  summarise(p = mean(delta_psi > 0), y = max(delta_psi, na.rm = TRUE) + 0.05,
            .groups = "drop") %>%
  mutate(label = sprintf("P(δ>0)=%.2f", p))

p_occ_contrast <- ggplot(contrast, aes(x = delta_psi)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50", linewidth = 0.6) +
  geom_density(fill = "#546E7A", colour = NA, alpha = 0.55) +
  geom_text(data = contrast_lab, aes(x = Inf, y = Inf, label = label),
            hjust = 1.05, vjust = 1.4, size = 3.1, colour = "grey25",
            inherit.aes = FALSE) +
  facet_wrap(~ season_f, nrow = 1, scales = "free_y") +
  scale_x_continuous(limits = c(-1, 1), breaks = c(-0.5, 0, 0.5)) +
  labs(title = "Contrast: ψ_Grassland − ψ_Agri",
       subtitle = "Positive δ = higher Grassland occupancy",
       x = expression(delta ~ "=" ~ psi[Grassland] - psi[Agri]),
       y = "Density (asymptotic draws)") +
  theme_wbb() + theme(legend.position = "none")
save_fig(p_occ_contrast, "01_occupancy_posterior_contrast.png", w = 10, h = 3.8)

# ---- 2) Density / ER --------------------------------------------------------
dens <- read.csv(file.path(OUTPUT_DIR, "02_density_grassland_agri_all.csv"),
                 stringsAsFactors = FALSE) %>%
  mutate(season_f = season_lab(season),
         stratum2 = factor(stratum2, levels = c("Grassland", "Agri")))
dodge_dens <- position_dodge(width = 0.75)

p_dens <- ggplot(dens, aes(x = season_f, y = density_per_km2, fill = stratum2)) +
  geom_col(position = dodge_dens, width = 0.7, colour = NA) +
  geom_errorbar(aes(ymin = density_lcl, ymax = density_ucl),
                position = dodge_dens, width = 0.2, linewidth = 0.5, colour = "grey25") +
  scale_fill_manual(values = stratum_cols) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(title = "WBB density by grassland vs agriculture",
       subtitle = "Shared pooled half-normal DF; D = n / (2 L ESW); bars = 95% CI",
       x = NULL, y = expression(Density~"(birds/"*km^2*")")) +
  theme_wbb()
save_fig(p_dens, "02_density_grassland_agri.png", w = 8, h = 4.5)

p_er <- ggplot(dens, aes(x = season_f, y = ER, fill = stratum2)) +
  geom_col(position = dodge_dens, width = 0.7, colour = NA) +
  geom_errorbar(aes(ymin = ER_lcl, ymax = ER_ucl),
                position = dodge_dens, width = 0.2, linewidth = 0.5, colour = "grey25") +
  scale_fill_manual(values = stratum_cols) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(title = "Encounter rate by grassland vs agriculture",
       subtitle = "Individuals per km; bars = 95% CI",
       x = NULL, y = "ER (birds / km)") +
  theme_wbb()
save_fig(p_er, "02_encounter_rate_grassland_agri.png", w = 8, h = 4.5)

# ---- 3) Persistence ---------------------------------------------------------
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
  geom_pointrange(aes(ymin = lcl, ymax = ucl),
                  position = position_dodge(width = 0.4), size = 0.55, linewidth = 0.8) +
  scale_colour_manual(values = stratum_cols) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
                     labels = percent_format(accuracy = 1)) +
  labs(title = "Multi-season occupancy dynamics",
       subtitle = "unmarked::colext; mean ± 95% CI from AIC-best model",
       x = NULL, y = "Rate") +
  theme_wbb()
save_fig(p_pers, "04_persistence_grassland_agri.png", w = 7.5, h = 4.5)

# ---- 4) Detection function --------------------------------------------------
wbb_det <- readRDS(file.path(INTERMEDIATE_DIR, "wbb_detections.rds"))
ds_fit <- readRDS(file.path(INTERMEDIATE_DIR, "02_best_ds_pooled.rds"))
esw_meta <- read.csv(file.path(OUTPUT_DIR, "02_ds_pooled_esw.csv"), stringsAsFactors = FALSE)

det_d <- wbb_det %>%
  filter(!is.na(distance), distance >= 0, distance <= DISTANCE_TRUNC_M) %>%
  as.data.frame()

sigma_m <- tryCatch(exp(as.numeric(ds_fit$ddf$par[1])), error = function(e) NA_real_)
x_seq <- seq(0, DISTANCE_TRUNC_M, length.out = 201)
if (!is.finite(sigma_m) || sigma_m <= 0) {
  # ponytail: recover σ from average.p if ddf par unreadable
  avg_p <- esw_meta$overall_average_p[1]
  w <- DISTANCE_TRUNC_M
  f <- function(s) (s / w) * sqrt(pi / 2) * (2 * pnorm(w / (s * sqrt(2))) - 1) - avg_p
  sigma_m <- tryCatch(uniroot(f, c(1, w * 2))$root, error = function(e) 40)
}
g_x <- exp(-(x_seq^2) / (2 * sigma_m^2))

binw <- 10
hist_max <- max(hist(det_d$distance, breaks = seq(0, DISTANCE_TRUNC_M, by = binw),
                     plot = FALSE)$counts)
curve_df <- data.frame(distance = x_seq, count_scaled = g_x * hist_max)
esw_m <- esw_meta$overall_esw_km[1] * 1000

p_df <- ggplot(det_d, aes(x = distance)) +
  geom_histogram(aes(y = after_stat(count)),
                 breaks = seq(0, DISTANCE_TRUNC_M, by = binw),
                 fill = "#90A4AE", colour = "white", linewidth = 0.3) +
  geom_line(data = curve_df, aes(x = distance, y = count_scaled),
            colour = "#1565C0", linewidth = 1.1, inherit.aes = FALSE) +
  geom_vline(xintercept = esw_m, linetype = "dashed", colour = "#C62828", linewidth = 0.7) +
  annotate("text", x = esw_m + 2, y = hist_max * 0.92, hjust = 0, size = 3.2,
           colour = "#C62828",
           label = sprintf("ESW = %.1f m\naverage.p = %.2f",
                           esw_m, esw_meta$overall_average_p[1])) +
  scale_x_continuous(limits = c(0, DISTANCE_TRUNC_M),
                     breaks = seq(0, DISTANCE_TRUNC_M, 20)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(title = "Pooled detection function (half-normal, null)",
       subtitle = sprintf("n = %d detections ≤ %d m", nrow(det_d), DISTANCE_TRUNC_M),
       x = "Perpendicular distance (m)", y = "Number of detections") +
  theme_wbb()
save_fig(p_df, "02_detection_function.png", w = 7.5, h = 4.5)

# ---- 5–6) Habitat / vegetation model compares -------------------------------
aicc_bars(file.path(OUTPUT_DIR, "03_habitat_PA_models.csv"),
          "Habitat drivers — PA model comparison",
          "Pooled winters, binomial GLMM (1|year)",
          "03_habitat_PA_model_compare.png")
aicc_bars(file.path(OUTPUT_DIR, "03_habitat_ER_models.csv"),
          "Habitat drivers — ER model comparison",
          "Pooled winters, Poisson GLMM (1|year) + effort offset",
          "03_habitat_ER_model_compare.png")

loadings_raw <- read.csv(file.path(OUTPUT_DIR, "03b_vegetation_pca_loadings.csv"),
                         stringsAsFactors = FALSE)
var_exp <- loadings_raw %>% filter(variable == "variance_explained")
loadings <- loadings_raw %>%
  filter(variable != "variance_explained") %>%
  pivot_longer(cols = starts_with("PC"), names_to = "PC", values_to = "loading") %>%
  filter(PC %in% c("PC1", "PC2"))

p_pca <- ggplot(loadings, aes(x = reorder(variable, loading), y = loading, fill = PC)) +
  geom_hline(yintercept = 0, colour = "grey60") +
  geom_col(position = position_dodge(width = 0.75), width = 0.7, colour = NA) +
  coord_flip() +
  scale_fill_manual(
    values = c(PC1 = "#1565C0", PC2 = "#00897B"),
    labels = c(PC1 = sprintf("PC1 (%.0f%%)", 100 * var_exp$PC1[1]),
               PC2 = sprintf("PC2 (%.0f%%)", 100 * var_exp$PC2[1]))
  ) +
  labs(title = "Vegetation PCA loadings",
       subtitle = "Triggered by |r|>0.6 / VIF collinearity check",
       x = NULL, y = "Loading") +
  theme_wbb()
save_fig(p_pca, "03b_vegetation_pca_loadings.png", w = 7.5, h = 4.5)

aicc_bars(file.path(OUTPUT_DIR, "03b_vegetation_PA_models.csv"),
          "Vegetation drivers — PA model comparison",
          "PCA predictors vs grass_cover_frac; ΔAICc ≤ 2 dashed",
          "03b_vegetation_PA_model_compare.png", h = 3.8)

# ---- 7) Combined summary panel ----------------------------------------------
p_combo <- plot_grid(
  p_occ + theme(legend.position = "none"),
  p_dens + theme(legend.position = "none"),
  p_pers,
  ncol = 1, align = "v", axis = "lr",
  rel_heights = c(1, 1, 1.05),
  labels = c("A", "B", "C"), label_fontface = "bold", label_size = 12
)
save_fig(p_combo, "00_summary_grassland_agri.png", w = 8, h = 11)

writeLines(c(
  "# Figures", "",
  "Generated by `05_figures.R`. All PNGs are 300 dpi.", "",
  "| File | Content |",
  "|---|---|",
  "| `00_summary_grassland_agri.png` | Occupancy / density / persistence stack |",
  "| `01_occupancy_grassland_agri.png` | ψ ± 95% CI |",
  "| `01_occupancy_posterior_violin.png` | Asymptotic ψ draws |",
  "| `01_occupancy_posterior_contrast.png` | ψ_G − ψ_A |",
  "| `02_density_grassland_agri.png` | Density bars |",
  "| `02_encounter_rate_grassland_agri.png` | ER bars |",
  "| `02_detection_function.png` | Distance hist + half-normal |",
  "| `03_habitat_PA_model_compare.png` | Habitat PA ΔAICc |",
  "| `03_habitat_ER_model_compare.png` | Habitat ER ΔAICc |",
  "| `03b_vegetation_pca_loadings.png` | PC loadings |",
  "| `03b_vegetation_PA_model_compare.png` | Vegetation PA ΔAICc |",
  "| `04_persistence_grassland_agri.png` | Persistence / col / ext |"
), file.path(FIG_DIR, "README.md"))
message("Figures done → ", FIG_DIR)
