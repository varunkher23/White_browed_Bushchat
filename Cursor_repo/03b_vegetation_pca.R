# =============================================================================
# 03b_vegetation_pca.R — vegetation-structure drivers (Winter 2023-2024)
# =============================================================================
# Segment PA/ER from segment_ER.csv + habitat form vegetation. PCA if collinear
# (|r|>0.6 pairs >1 or VIF>5). Competing GLM set ≤2 terms; AICc + parsimony.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(janitor)
})

source("Cursor_repo/config.R")
ensure_dirs()

SEASON_HAB <- "Winter_2023-2024"

# All surveyed segments that winter (incl. adaptive clusters outside the design)
bird23 <- readRDS(BIRD_RDS) %>%
  filter(
    Site_Name == "dnp", method == "line", Survey_Season == SEASON_HAB,
    !is.na(Transect_Name_2), !grepl("trial|NA_NA", Transect_Name_2)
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

er23_full <- bird23 %>%
  distinct(KEY, Transect_Name_2, Length) %>%
  group_by(Transect_Name_2) %>%
  summarise(n_surveys = n(), effort_km = sum(Length, na.rm = TRUE), .groups = "drop") %>%
  left_join(
    bird23 %>%
      filter(Species == SPECIES) %>%
      group_by(Transect_Name_2) %>%
      summarise(n_wbb = sum(Number, na.rm = TRUE), .groups = "drop"),
    by = "Transect_Name_2"
  ) %>%
  mutate(
    n_wbb = ifelse(is.na(n_wbb), 0, n_wbb),
    ER = n_wbb / effort_km,
    PA = as.integer(n_wbb > 0),
    seg_id = Transect_Name_2
  )

# Habitat form + vegetation branches
form <- read.csv(file.path(HABITAT_DIR, "form-1__gib-habitat-ecology.csv"),
                 check.names = FALSE, stringsAsFactors = FALSE) %>%
  clean_names() %>%
  mutate(
    seg_id = paste(x4_grid_id, x5_minor_id2, sep = "_"),
    field_stratum2 = ifelse(x20_dominant_landcove == "Fallow agriculture",
                            "Agri", "Grassland")
  ) %>%
  filter(seg_id %in% er23_full$seg_id)

trees <- read.csv(file.path(HABITAT_DIR, "branch-1__vegetation-trees.csv"),
                  check.names = FALSE, stringsAsFactors = FALSE) %>%
  clean_names() %>%
  mutate(
    foliar_volume = x47_number * 1.57 * (x44_height_in_m - x46_canopy_start_heig) *
      (x45_diameter_in_m / 2)^2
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

GRASS_GENERA <- c("Dactyloctenium", "Lasiurus", "Aristida", "Cenchrus", "Cynodon",
                  "Eragrostis", "Panicum", "Sporobolus", "Poa ", "Digitaria")
HEIGHT_MID <- c(
  "0" = 0, "1-20" = 10, "21-40" = 30, "41-60" = 50, "61-80" = 70,
  "81-100" = 90, "101-120" = 110, "121-140" = 130, "141-160" = 150,
  "161-180" = 170, "181-200" = 190
)

understory_raw <- read.csv(file.path(HABITAT_DIR, "branch-5__understory.csv"),
                           check.names = FALSE, stringsAsFactors = FALSE) %>%
  clean_names() %>%
  mutate(
    species_clean = trimws(gsub('^"|"$', "", x28_species)),
    is_none = is.na(species_clean) | species_clean == "" | species_clean == "None",
    height_mid = unname(HEIGHT_MID[as.character(x31_hight_class)]),
    cover_low = as.numeric(sub("-.*", "", x32_percent_cover_cla)),
    is_grass = !is_none & grepl(paste(GRASS_GENERA, collapse = "|"),
                                species_clean, ignore.case = TRUE)
  )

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
  mutate(grass_cover_frac = ifelse(veg_cover_sum > 0, grass_cover_sum / veg_cover_sum, 0))

disturb <- read.csv(file.path(HABITAT_DIR, "branch-3__disturbance-data.csv"),
                    check.names = FALSE, stringsAsFactors = FALSE) %>%
  clean_names() %>%
  group_by(ec5_branch_owner_uuid) %>%
  summarise(n_disturb_records = n(), .groups = "drop")

VEG_VARS <- c("tree_foliar_vol", "tree_density", "shrub_volume", "shrub_density",
              "understory_volume", "grass_cover_frac")

hab_seg <- form %>%
  select(ec5_uuid, seg_id, field_stratum2) %>%
  left_join(trees, by = c("ec5_uuid" = "ec5_branch_owner_uuid")) %>%
  left_join(shrubs, by = c("ec5_uuid" = "ec5_branch_owner_uuid")) %>%
  left_join(understory_plot, by = c("ec5_uuid" = "ec5_branch_owner_uuid")) %>%
  left_join(disturb, by = c("ec5_uuid" = "ec5_branch_owner_uuid")) %>%
  mutate(across(all_of(VEG_VARS), \(x) ifelse(is.na(x), 0, x)),
         disturb_present = as.integer(!is.na(n_disturb_records) & n_disturb_records > 0)) %>%
  group_by(seg_id, field_stratum2) %>%
  summarise(across(all_of(VEG_VARS), \(x) mean(x, na.rm = TRUE)), .groups = "drop")

dat <- er23_full %>%
  inner_join(hab_seg, by = "seg_id") %>%
  mutate(field_stratum2 = factor(field_stratum2, levels = c("Grassland", "Agri")))
write.csv(dat, file.path(INTERMEDIATE_DIR, "vegetation_bird_segment.csv"), row.names = FALSE)
message("Segments with veg+bird: ", nrow(dat), "; PA+: ", sum(dat$PA))

# Collinearity → PCA if needed
veg_mat <- as.matrix(dat[, VEG_VARS, drop = FALSE])
cor_mat <- cor(veg_mat, use = "pairwise.complete.obs")
write.csv(as.data.frame(cor_mat), file.path(OUTPUT_DIR, "03b_vegetation_correlations.csv"))

vif_vals <- vapply(VEG_VARS, function(v) {
  fit <- tryCatch(lm(as.formula(paste(v, "~", paste(setdiff(VEG_VARS, v), collapse = "+"))),
                     data = as.data.frame(veg_mat)),
                  error = function(e) NULL)
  if (is.null(fit)) return(NA_real_)
  r2 <- summary(fit)$r.squared
  if (r2 >= 1) Inf else 1 / (1 - r2)
}, numeric(1))

n_high_cor <- sum(abs(cor_mat[upper.tri(cor_mat)]) > 0.6, na.rm = TRUE)
max_vif <- suppressWarnings(max(vif_vals[is.finite(vif_vals)], na.rm = TRUE))
use_pca <- (n_high_cor > 1) || (is.finite(max_vif) && max_vif > 5)
message("Collinearity: |r|>0.6 pairs=", n_high_cor, "; max VIF=", round(max_vif, 2),
        " → use_pca=", use_pca)

pca_note <- "PCA not required; raw vegetation variables used."
if (use_pca) {
  pca <- prcomp(veg_mat, center = TRUE, scale. = TRUE)
  var_exp <- pca$sdev^2 / sum(pca$sdev^2)
  n_pc <- min(3, ncol(pca$rotation))
  pc_cols <- paste0("PC", seq_len(n_pc))
  loadings <- as.data.frame(pca$rotation[, seq_len(n_pc), drop = FALSE])
  names(loadings) <- pc_cols
  loadings$variable <- rownames(loadings)
  var_row <- data.frame(variable = "variance_explained",
                        as.list(setNames(round(var_exp[seq_len(n_pc)], 4), pc_cols)),
                        check.names = FALSE)
  write.csv(rbind(loadings[, c("variable", pc_cols)], var_row),
            file.path(OUTPUT_DIR, "03b_vegetation_pca_loadings.csv"), row.names = FALSE)
  pc_scores <- as.data.frame(pca$x[, seq_len(min(2, ncol(pca$x))), drop = FALSE])
  names(pc_scores) <- paste0("PC", seq_len(ncol(pc_scores)))
  dat <- cbind(dat, pc_scores)
  pca_note <- sprintf("PCA used: PC1=%.1f%%, PC2=%.1f%%.",
                      100 * var_exp[1],
                      if (length(var_exp) > 1) 100 * var_exp[2] else 0)
}

if (use_pca) {
  model_formulas_pa <- list(
    null = PA ~ 1, PC1 = PA ~ PC1, PC1_PC2 = PA ~ PC1 + PC2,
    grass_cover_frac = PA ~ grass_cover_frac
  )
  model_formulas_er <- list(
    null = n_wbb ~ 1, PC1 = n_wbb ~ PC1, PC1_PC2 = n_wbb ~ PC1 + PC2,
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

fit_competing <- function(resp_type, formulas) {
  fits <- list(); rows <- list()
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
  list(table = select_parsimony(bind_rows(rows), "AICc", model_complexity), fits = fits)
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
if (!is.null(pa_coef)) {
  write.csv(pa_coef, file.path(OUTPUT_DIR, "03b_vegetation_PA_best_coefs.csv"),
            row.names = FALSE)
}
if (!is.null(er_coef)) {
  write.csv(er_coef, file.path(OUTPUT_DIR, "03b_vegetation_ER_best_coefs.csv"),
            row.names = FALSE)
}

seg_xy <- read.csv(file.path(INTERMEDIATE_DIR, "segment_centroids.csv"),
                   stringsAsFactors = FALSE)
mi_pa <- moran_knn(dat$PA, dat$seg_id, seg_xy)
mi_pa_resid <- if (!is.null(pa_res$fits[[pa_best_name]])) {
  moran_knn(residuals(pa_res$fits[[pa_best_name]], type = "pearson"), dat$seg_id, seg_xy)
} else NULL
moran_tab <- bind_rows(
  if (!is.null(mi_pa)) cbind(what = "PA_raw", mi_pa),
  if (!is.null(mi_pa_resid)) cbind(what = paste0("PA_resid_", pa_best_name), mi_pa_resid)
)
write.csv(moran_tab, file.path(OUTPUT_DIR, "03b_vegetation_moran.csv"), row.names = FALSE)

writeLines(c(
  "# Vegetation-structure drivers (Winter 2023-2024)", "",
  paste0("- Segments: ", nrow(dat), "; PA+: ", sum(dat$PA)),
  paste0("- Variables: ", paste(VEG_VARS, collapse = ", ")),
  paste0("- Collinearity: ", n_high_cor, " |r|>0.6; max VIF=", round(max_vif, 2)),
  paste0("- ", pca_note), "",
  paste0("## PA best: **", pa_best_name, "** (AICc=",
         round(pa_res$table$AICc[pa_res$table$selected][1], 2), ")"),
  paste0("## ER best: **", er_best_name, "** (AICc=",
         round(er_res$table$AICc[er_res$table$selected][1], 2), ")"), "",
  "## Moran's I (k=4)",
  if (!is.null(mi_pa)) {
    paste0("- PA raw: I=", round(mi_pa$observed, 3),
           " (E=", round(mi_pa$expected, 3), "), n=", mi_pa$n)
  } else "- PA raw: not computed",
  if (!is.null(mi_pa_resid)) {
    paste0("- PA resid (", pa_best_name, "): I=", round(mi_pa_resid$observed, 3),
           " (E=", round(mi_pa_resid$expected, 3), "), n=", mi_pa_resid$n)
  }
), file.path(OUTPUT_DIR, "03b_vegetation_summary.md"))
message("Vegetation done. n=", nrow(dat))
