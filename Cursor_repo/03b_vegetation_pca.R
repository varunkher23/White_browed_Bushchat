# 03b_vegetation_pca.R
# Fine vegetation-structure drivers of WBB PA/ER at segment level (Winter 2023-2024).
# Same segment set as 03_habitat_association.R (design + adaptive-cluster segments).
#
# Expands vegetation covariates beyond 03's tree_foliar_vol/shrub_volume/understory_cover:
#   tree_density, shrub_density, understory_volume, grass_cover_frac.
# Uses PCA to reduce dimensionality "if required" (checked via correlation/VIF), then
# fits a <=2-term competing model set (same AICc approach as 03) for PA and ER.
#
# understory_volume = height-class midpoint (cm) x percent-cover (class lower bound),
# summed across height-class records within a plot. "None" rows have height class "0"
# so contribute 0 to volume. grass_cover_frac excludes "None" rows (bare ground).

suppressPackageStartupMessages({
  library(dplyr)
  library(janitor)
})

source("Cursor_repo/config.R")
ensure_dirs()

SEASON_HAB <- "Winter_2023-2024"

# ---- 1) Segment-level bird PA/ER (design + adaptive), same as 03 -----------

raw <- readRDS(BIRD_RDS)
bird23 <- raw %>%
  filter(
    Site_Name == "dnp",
    method == "line",
    Survey_Season == SEASON_HAB,
    !is.na(Transect_Name_2),
    !grepl("trial|NA_NA", Transect_Name_2)
  ) %>%
  mutate(
    Transect_Name_2 = as.character(Transect_Name_2),
    Length = as.numeric(Length),
    Length = ifelse(is.na(Length) | Length <= 0, 0.5, Length),
    Length = ifelse(Length > 2, Length / 1000, Length),
    Number = as.numeric(Number)
  )
if ("Season" %in% names(bird23)) {
  bird23 <- bird23 %>% filter(is.na(Season) | Season == "Winter")
}

seg_effort23 <- bird23 %>%
  distinct(KEY, Transect_Name_2, Length) %>%
  group_by(Transect_Name_2) %>%
  summarise(n_surveys = n(), effort_km = sum(Length, na.rm = TRUE), .groups = "drop")

seg_wbb23 <- bird23 %>%
  filter(Species == SPECIES) %>%
  group_by(Transect_Name_2) %>%
  summarise(n_wbb = sum(Number, na.rm = TRUE), .groups = "drop")

er23_full <- seg_effort23 %>%
  left_join(seg_wbb23, by = "Transect_Name_2") %>%
  mutate(
    n_wbb = ifelse(is.na(n_wbb), 0, n_wbb),
    ER = n_wbb / effort_km,
    PA = as.integer(n_wbb > 0)
  )

# ---- 2) Habitat form + expanded vegetation variables -----------------------

form <- read.csv(file.path(HABITAT_DIR, "form-1__gib-habitat-ecology.csv"),
                 check.names = FALSE, stringsAsFactors = FALSE) %>%
  clean_names() %>%
  mutate(
    seg_id = paste(x4_grid_id, x5_minor_id2, sep = "_"),
    field_stratum2 = ifelse(x20_dominant_landcove == "Fallow agriculture", "Agri", "Grassland")
  ) %>%
  filter(seg_id %in% er23_full$Transect_Name_2)

trees <- read.csv(file.path(HABITAT_DIR, "branch-1__vegetation-trees.csv"),
                  check.names = FALSE, stringsAsFactors = FALSE) %>%
  clean_names() %>%
  mutate(
    foliar_volume = x47_number * 1.57 * (x44_height_in_m - x46_canopy_start_heig) *
      (x45_diameter_in_m / 2) * (x45_diameter_in_m / 2)
  ) %>%
  group_by(ec5_branch_owner_uuid) %>%
  summarise(
    tree_foliar_vol = sum(foliar_volume, na.rm = TRUE),
    tree_density = sum(x47_number, na.rm = TRUE),
    .groups = "drop"
  )

shrubs <- read.csv(file.path(HABITAT_DIR, "branch-2__vegetation-shrubs.csv"),
                   check.names = FALSE, stringsAsFactors = FALSE) %>%
  clean_names() %>%
  mutate(volume = (x56_diameter_in_cm / 100) * x57_number * (x55_height_in_cm / 100)) %>%
  group_by(ec5_branch_owner_uuid) %>%
  summarise(
    shrub_volume = sum(volume, na.rm = TRUE) * 2.5,
    shrub_density = sum(x57_number, na.rm = TRUE),
    .groups = "drop"
  )

# Grass genera present in the understory species list (desert grasses); everything
# else (and "None") is treated as non-grass forb/shrub/bare for grass_cover_frac.
GRASS_GENERA <- c("Dactyloctenium", "Lasiurus", "Aristida", "Cenchrus", "Cynodon",
                   "Eragrostis", "Panicum", "Sporobolus", "Poa ", "Digitaria")

understory_raw <- read.csv(file.path(HABITAT_DIR, "branch-5__understory.csv"),
                           check.names = FALSE, stringsAsFactors = FALSE) %>%
  clean_names() %>%
  mutate(
    species_clean = trimws(gsub('^"|"$', "", x28_species)),
    is_none = is.na(species_clean) | species_clean == "" | species_clean == "None",
    # Height-class midpoint (cm); "0" = bare / no vegetation stature.
    height_mid = case_when(
      x31_hight_class == "0" ~ 0,
      x31_hight_class == "1-20" ~ 10,
      x31_hight_class == "21-40" ~ 30,
      x31_hight_class == "41-60" ~ 50,
      x31_hight_class == "61-80" ~ 70,
      x31_hight_class == "81-100" ~ 90,
      x31_hight_class == "101-120" ~ 110,
      x31_hight_class == "121-140" ~ 130,
      x31_hight_class == "141-160" ~ 150,
      x31_hight_class == "161-180" ~ 170,
      x31_hight_class == "181-200" ~ 190,
      TRUE ~ NA_real_
    ),
    cover_low = as.numeric(sub("-.*", "", x32_percent_cover_cla)),
    is_grass = !is_none & grepl(paste(GRASS_GENERA, collapse = "|"), species_clean, ignore.case = TRUE)
  )

# Per height class within a plot: volume = height midpoint x summed percent cover;
# then sum across height classes. Equivalent to sum(height_mid * cover) over rows.
understory_plot <- understory_raw %>%
  group_by(ec5_branch_owner_uuid, height_mid) %>%
  summarise(
    cover_sum = sum(cover_low, na.rm = TRUE),
    veg_cover = sum(cover_low[!is_none], na.rm = TRUE),
    grass_cover = sum(cover_low[is_grass], na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(ec5_branch_owner_uuid) %>%
  summarise(
    understory_volume = sum(height_mid * cover_sum, na.rm = TRUE),
    veg_cover_sum = sum(veg_cover, na.rm = TRUE),
    grass_cover_sum = sum(grass_cover, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    grass_cover_frac = ifelse(veg_cover_sum > 0, grass_cover_sum / veg_cover_sum, 0)
  )

disturb <- read.csv(file.path(HABITAT_DIR, "branch-3__disturbance-data.csv"),
                    check.names = FALSE, stringsAsFactors = FALSE) %>%
  clean_names() %>%
  group_by(ec5_branch_owner_uuid) %>%
  summarise(n_disturb_records = n(), .groups = "drop")

hab <- form %>%
  select(ec5_uuid, seg_id, field_stratum2) %>%
  left_join(trees, by = c("ec5_uuid" = "ec5_branch_owner_uuid")) %>%
  left_join(shrubs, by = c("ec5_uuid" = "ec5_branch_owner_uuid")) %>%
  left_join(understory_plot, by = c("ec5_uuid" = "ec5_branch_owner_uuid")) %>%
  left_join(disturb, by = c("ec5_uuid" = "ec5_branch_owner_uuid")) %>%
  mutate(
    tree_foliar_vol = ifelse(is.na(tree_foliar_vol), 0, tree_foliar_vol),
    tree_density = ifelse(is.na(tree_density), 0, tree_density),
    shrub_volume = ifelse(is.na(shrub_volume), 0, shrub_volume),
    shrub_density = ifelse(is.na(shrub_density), 0, shrub_density),
    understory_volume = ifelse(is.na(understory_volume), 0, understory_volume),
    grass_cover_frac = ifelse(is.na(grass_cover_frac), 0, grass_cover_frac),
    disturb_present = as.integer(!is.na(n_disturb_records) & n_disturb_records > 0)
  )

# The six candidate vegetation-structure predictors carried into PCA / models.
VEG_VARS <- c("tree_foliar_vol", "tree_density", "shrub_volume", "shrub_density",
              "understory_volume", "grass_cover_frac")

# Collapse plots to one row per segment (mean of each vegetation variable).
hab_seg <- hab %>%
  group_by(seg_id, field_stratum2) %>%
  summarise(across(all_of(VEG_VARS), \(x) mean(x, na.rm = TRUE)), .groups = "drop")

dat <- er23_full %>%
  rename(seg_id = Transect_Name_2) %>%
  inner_join(hab_seg, by = "seg_id") %>%
  mutate(field_stratum2 = factor(field_stratum2, levels = c("Grassland", "Agri")))

write.csv(dat, file.path(INTERMEDIATE_DIR, "vegetation_bird_segment.csv"), row.names = FALSE)
message("Segments with vegetation + bird data: ", nrow(dat), "; WBB-positive: ", sum(dat$PA))

# ---- 3) Collinearity check -> PCA "if required" ----------------------------

veg_mat <- as.matrix(dat[, VEG_VARS, drop = FALSE])
cor_mat <- cor(veg_mat, use = "pairwise.complete.obs")
write.csv(as.data.frame(cor_mat), file.path(OUTPUT_DIR, "03b_vegetation_correlations.csv"))

# Variance Inflation Factor for each variable: regress it on the others and take
# 1/(1-R^2). High VIF => that variable is largely explained by the rest
# (multicollinearity), which destabilises GLM coefficients.
compute_vif <- function(df) {
  vars <- names(df)
  vapply(vars, function(v) {
    others <- setdiff(vars, v)
    fml <- as.formula(paste(v, "~", paste(others, collapse = " + ")))
    fit <- tryCatch(lm(fml, data = df), error = function(e) NULL)
    if (is.null(fit)) return(NA_real_)
    r2 <- summary(fit)$r.squared
    if (r2 >= 1) return(Inf)
    1 / (1 - r2)
  }, numeric(1))
}
vif_vals <- compute_vif(as.data.frame(veg_mat))

# Decision rule for "PCA if required": switch to principal components when the
# raw variables are meaningfully collinear — more than one |r|>0.6 pair OR any
# VIF>5. Otherwise keep the interpretable raw variables.
offdiag <- cor_mat[upper.tri(cor_mat)]
n_high_cor <- sum(abs(offdiag) > 0.6, na.rm = TRUE)
max_vif <- suppressWarnings(max(vif_vals[is.finite(vif_vals)], na.rm = TRUE))
use_pca <- (n_high_cor > 1) || (is.finite(max_vif) && max_vif > 5)

message("Collinearity check: n |r|>0.6 pairs = ", n_high_cor, "; max VIF = ", round(max_vif, 2),
        " -> use_pca = ", use_pca)

pca_note <- character(0)
predictor_vars <- VEG_VARS
pc_scores <- NULL
if (use_pca) {
  # Centre + scale (variables are on different units), then take principal
  # components. PC1/PC2 scores per segment become the model predictors.
  pca <- prcomp(veg_mat, center = TRUE, scale. = TRUE)
  var_exp <- pca$sdev^2 / sum(pca$sdev^2)
  n_pc_report <- min(3, ncol(pca$rotation))
  pc_cols <- paste0("PC", seq_len(n_pc_report))
  loadings <- as.data.frame(pca$rotation[, seq_len(n_pc_report), drop = FALSE])
  names(loadings) <- pc_cols
  loadings$variable <- rownames(loadings)
  loadings <- loadings[, c("variable", pc_cols)]
  var_row <- as.data.frame(matrix(round(var_exp[seq_len(n_pc_report)], 4), nrow = 1))
  names(var_row) <- pc_cols
  var_row$variable <- "variance_explained"
  var_row <- var_row[, c("variable", pc_cols)]
  loadings_out <- rbind(loadings, var_row)
  write.csv(loadings_out, file.path(OUTPUT_DIR, "03b_vegetation_pca_loadings.csv"), row.names = FALSE)
  pc_scores <- as.data.frame(pca$x[, seq_len(min(2, ncol(pca$x))), drop = FALSE])
  names(pc_scores) <- paste0("PC", seq_len(ncol(pc_scores)))
  dat <- cbind(dat, pc_scores)
  predictor_vars <- names(pc_scores)
  pca_note <- c(
    sprintf("PCA used (collinearity trigger): PC1 explains %.1f%%, PC2 explains %.1f%% of variance.",
            100 * var_exp[1], if (length(var_exp) > 1) 100 * var_exp[2] else 0)
  )
} else {
  pca_note <- "PCA not required (low collinearity); raw vegetation variables used directly."
}

# ---- 4) Competing model set (<=2 terms) -------------------------------------
# Predictors differ depending on the PCA decision: if PCA was triggered we
# compete PC axes (plus grass_cover_frac, kept for direct interpretability);
# otherwise we compete the raw vegetation variables. Capped at 2 terms.

if (use_pca) {
  model_formulas_pa <- list(
    null = PA ~ 1,
    PC1 = PA ~ PC1,
    PC1_PC2 = PA ~ PC1 + PC2,
    grass_cover_frac = PA ~ grass_cover_frac
  )
  model_formulas_er <- list(
    null = n_wbb ~ 1,
    PC1 = n_wbb ~ PC1,
    PC1_PC2 = n_wbb ~ PC1 + PC2,
    grass_cover_frac = n_wbb ~ grass_cover_frac
  )
  model_complexity <- c(null = 0, PC1 = 1, PC1_PC2 = 2, grass_cover_frac = 1)
} else {
  model_formulas_pa <- list(
    null = PA ~ 1,
    tree_foliar_vol = PA ~ tree_foliar_vol,
    shrub_volume = PA ~ shrub_volume,
    understory_volume = PA ~ understory_volume,
    grass_cover_frac = PA ~ grass_cover_frac,
    grass_shrub = PA ~ grass_cover_frac + shrub_volume
  )
  model_formulas_er <- list(
    null = n_wbb ~ 1,
    tree_foliar_vol = n_wbb ~ tree_foliar_vol,
    shrub_volume = n_wbb ~ shrub_volume,
    understory_volume = n_wbb ~ understory_volume,
    grass_cover_frac = n_wbb ~ grass_cover_frac,
    grass_shrub = n_wbb ~ grass_cover_frac + shrub_volume
  )
  model_complexity <- c(null = 0, tree_foliar_vol = 1, shrub_volume = 1,
                         understory_volume = 1, grass_cover_frac = 1, grass_shrub = 2)
}

aicc <- function(fit) {
  k <- length(coef(fit))
  n <- nobs(fit)
  AIC(fit) + (2 * k * (k + 1)) / max(n - k - 1, 1)
}

fit_competing <- function(resp_type, formulas) {
  rows <- list()
  fits <- list()
  for (nm in names(formulas)) {
    fit <- tryCatch({
      if (resp_type == "PA") {
        glm(formulas[[nm]], family = binomial, data = dat)
      } else {
        glm(formulas[[nm]], family = poisson, offset = log(dat$effort_km), data = dat)
      }
    }, error = function(e) NULL)
    fits[[nm]] <- fit
    rows[[nm]] <- data.frame(
      response = resp_type, model = nm,
      formula = paste(deparse(formulas[[nm]]), collapse = ""),
      n_terms = model_complexity[[nm]],
      converged = !is.null(fit) && isTRUE(fit$converged),
      AICc = if (is.null(fit)) NA_real_ else aicc(fit),
      stringsAsFactors = FALSE
    )
  }
  tab <- bind_rows(rows) %>% filter(!is.na(AICc), converged) %>% arrange(AICc)
  if (nrow(tab) > 0) {
    tab$delta_AICc <- tab$AICc - min(tab$AICc)
    cand <- tab %>% filter(delta_AICc <= 2)
    cand$complexity <- model_complexity[cand$model]
    best <- cand %>% arrange(complexity, AICc) %>% slice(1)
    tab$selected <- tab$model == best$model
  } else {
    tab$delta_AICc <- numeric(0)
    tab$selected <- logical(0)
  }
  list(table = tab, fits = fits)
}

pa_res <- fit_competing("PA", model_formulas_pa)
er_res <- fit_competing("ER", model_formulas_er)
write.csv(pa_res$table, file.path(OUTPUT_DIR, "03b_vegetation_PA_models.csv"), row.names = FALSE)
write.csv(er_res$table, file.path(OUTPUT_DIR, "03b_vegetation_ER_models.csv"), row.names = FALSE)

pa_best_name <- pa_res$table$model[pa_res$table$selected][1]
er_best_name <- er_res$table$model[er_res$table$selected][1]

coef_tab <- function(fit) {
  if (is.null(fit)) return(NULL)
  cf <- summary(fit)$coefficients
  data.frame(term = rownames(cf), estimate = cf[, 1], se = cf[, 2], p = cf[, 4],
             stringsAsFactors = FALSE)
}
pa_coef <- coef_tab(pa_res$fits[[pa_best_name]])
er_coef <- coef_tab(er_res$fits[[er_best_name]])
if (!is.null(pa_coef)) write.csv(pa_coef, file.path(OUTPUT_DIR, "03b_vegetation_PA_best_coefs.csv"), row.names = FALSE)
if (!is.null(er_coef)) write.csv(er_coef, file.path(OUTPUT_DIR, "03b_vegetation_ER_best_coefs.csv"), row.names = FALSE)

# ---- 5) Spatial autocorrelation (Moran's I) ---------------------------------

seg_xy <- read.csv(file.path(INTERMEDIATE_DIR, "segment_centroids.csv"), stringsAsFactors = FALSE)

moran_generic <- function(values, seg_ids, xy, k = 4) {
  xy2 <- xy[match(seg_ids, xy$seg_id), ]
  ok <- !is.na(xy2$lon) & !is.na(values)
  if (sum(ok) < (k + 2)) return(NULL)
  values <- values[ok]
  coords <- as.matrix(xy2[ok, c("lon", "lat")])
  n <- nrow(coords)
  d <- as.matrix(dist(coords))
  diag(d) <- Inf
  kk <- min(k, n - 1L)
  w <- matrix(0, n, n)
  for (i in seq_len(n)) {
    nn <- order(d[i, ])[seq_len(kk)]
    w[i, nn] <- 1
  }
  w <- (w + t(w)) > 0
  storage.mode(w) <- "numeric"
  z <- values - mean(values)
  den <- sum(z^2)
  if (den == 0) return(data.frame(observed = 0, expected = -1 / (n - 1), n = n))
  num <- as.numeric(t(z) %*% w %*% z)
  s0 <- sum(w)
  data.frame(observed = (n / s0) * (num / den), expected = -1 / (n - 1), n = n)
}

mi_pa <- moran_generic(dat$PA, dat$seg_id, seg_xy)
mi_pa_resid <- if (!is.null(pa_res$fits[[pa_best_name]])) {
  moran_generic(residuals(pa_res$fits[[pa_best_name]], type = "pearson"), dat$seg_id, seg_xy)
} else NULL

moran_tab <- bind_rows(
  if (!is.null(mi_pa)) cbind(what = "PA_raw", mi_pa) else NULL,
  if (!is.null(mi_pa_resid)) cbind(what = paste0("PA_resid_", pa_best_name), mi_pa_resid) else NULL
)
write.csv(moran_tab, file.path(OUTPUT_DIR, "03b_vegetation_moran.csv"), row.names = FALSE)

# ---- 6) Summary --------------------------------------------------------------

summ <- c(
  "# Vegetation-structure drivers (Winter 2023-2024, segment level)",
  "",
  paste0("- Segments: ", nrow(dat), "; WBB-positive: ", sum(dat$PA)),
  paste0("- Vegetation variables: ", paste(VEG_VARS, collapse = ", ")),
  "",
  paste0("- Collinearity check: ", n_high_cor, " pair(s) with |r|>0.6; max VIF=", round(max_vif, 2)),
  paste0("- ", pca_note),
  "",
  "Competing set capped at <=2 predictor terms; treat as exploratory / hypothesis-generating",
  "given only ~8 WBB-positive segments. `understory_volume` = height-class midpoint x",
  "percent-cover, summed across height classes; `grass_cover_frac` excludes 'None' quadrats",
  "(bare ground, not vegetation).",
  "",
  "## Presence/Absence",
  paste0("- Best model: **", pa_best_name, "** (AICc=",
         round(pa_res$table$AICc[pa_res$table$selected][1], 2), ")"),
  "",
  "## Encounter rate (Poisson + effort offset)",
  paste0("- Best model: **", er_best_name, "** (AICc=",
         round(er_res$table$AICc[er_res$table$selected][1], 2), ")"),
  "",
  "## Spatial autocorrelation (Moran's I, k=4 nearest, segment centroids)",
  if (!is.null(mi_pa)) paste0("- PA (raw): ", round(mi_pa$observed, 3),
                               " (expected ", round(mi_pa$expected, 3), "), n=", mi_pa$n) else "- PA (raw): not computed",
  if (!is.null(mi_pa_resid)) paste0("- PA residuals (best model, ", pa_best_name, "): ",
                                     round(mi_pa_resid$observed, 3), " (expected ",
                                     round(mi_pa_resid$expected, 3), "), n=", mi_pa_resid$n) else NULL,
  "",
  "Full candidate tables: `03b_vegetation_PA_models.csv`, `03b_vegetation_ER_models.csv`.",
  "Correlations: `03b_vegetation_correlations.csv`.",
  if (use_pca) "PCA loadings: `03b_vegetation_pca_loadings.csv`." else NULL,
  "Moran's I: `03b_vegetation_moran.csv`."
)
writeLines(summ, file.path(OUTPUT_DIR, "03b_vegetation_summary.md"))
message("Vegetation PCA analysis done. n segments = ", nrow(dat))
