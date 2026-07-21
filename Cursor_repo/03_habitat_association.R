# 03_habitat_association.R
# Habitat drivers of WBB presence/absence (PA) and encounter rate (ER) at segment level.
# Winter 2023-2024 only (the one season with habitat plots).
#
# Segment set = stratified-design segments (from segment_ER.csv) UNION adaptive-cluster
# segments that have both a habitat plot and a Winter 2023-2024 DNP line survey but sit
# outside the GRASSLAND/AGRI design lists (rebuilt here directly from BirdData, since
# 00_prepare_data.R's `keep_segment()` deliberately excludes them from the main pipeline).
#
# Grassland-vs-Agri classification here uses the FIELD-RECORDED dominant land cover from
# the habitat form itself (`20_Dominant_landcove`), not the manually curated design list,
# so every segment (stratified + adaptive) gets a consistent tag. This is a different
# source than `stratum2` used in 01/02/04 and is intentional -- flagged in the summary.
#
# Competing model set capped at <=2 predictor terms (only ~8 WBB-positive segments).

suppressPackageStartupMessages({
  library(dplyr)
  library(janitor)
})

source("Cursor_repo/config.R")
ensure_dirs()

SEASON_HAB <- "Winter_2023-2024"

# ---- 1) Segment-level bird PA/ER, rebuilt directly from raw data -----------
# (covers both stratified-design and adaptive-cluster segments; segment_ER.csv only
# has the former.)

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
  summarise(n_wbb = sum(Number, na.rm = TRUE), n_obs = n(), .groups = "drop")

er23_full <- seg_effort23 %>%
  left_join(seg_wbb23, by = "Transect_Name_2") %>%
  mutate(
    n_wbb = ifelse(is.na(n_wbb), 0, n_wbb),
    n_obs = ifelse(is.na(n_obs), 0, n_obs),
    ER = n_wbb / effort_km,
    PA = as.integer(n_wbb > 0),
    analysis_site = assign_analysis_site(Transect_Name_2)
  )

message("Segments with Winter 2023-2024 DNP line survey (design + adaptive): ", nrow(er23_full))

# ---- 2) Habitat form + branches --------------------------------------------

form <- read.csv(file.path(HABITAT_DIR, "form-1__gib-habitat-ecology.csv"),
                 check.names = FALSE, stringsAsFactors = FALSE) %>%
  clean_names() %>%
  mutate(
    seg_id = paste(x4_grid_id, x5_minor_id2, sep = "_"),
    field_stratum2 = ifelse(x20_dominant_landcove == "Fallow agriculture", "Agri", "Grassland")
  )

form <- form %>% filter(seg_id %in% er23_full$Transect_Name_2)

# Define "adaptive" against the primary stratified frame, not segment_ER.csv:
# that intermediate now also contains season-specific supplemental grids for
# year-wise occupancy/density, which must remain adaptive in this habitat study.
adaptive_segs <- er23_full$Transect_Name_2[
  !vapply(er23_full$Transect_Name_2, keep_primary_segment, logical(1))
]
adaptive_segs <- intersect(adaptive_segs, form$seg_id)
message("Adaptive-cluster segments added (habitat + bird match, outside design): ",
        length(adaptive_segs), if (length(adaptive_segs) > 0) paste0(" (", paste(adaptive_segs, collapse = ", "), ")") else "")

# Tree foliar volume per plot: cone-ish canopy volume approximation, summed over
# all trees. 1.57 ~ (pi/2) shape constant; height above canopy start x radius^2.
# Column names are the Epicollect field numbers (x44 height, x45 diameter, etc.).
trees <- read.csv(file.path(HABITAT_DIR, "branch-1__vegetation-trees.csv"),
                  check.names = FALSE, stringsAsFactors = FALSE) %>%
  clean_names() %>%
  mutate(
    foliar_volume = x47_number * 1.57 * (x44_height_in_m - x46_canopy_start_heig) *
      (x45_diameter_in_m / 2) * (x45_diameter_in_m / 2)
  ) %>%
  group_by(ec5_branch_owner_uuid) %>%
  summarise(tree_foliar_vol = sum(foliar_volume, na.rm = TRUE), .groups = "drop")

# Shrub volume per plot: box-volume (diameter x number x height, converted to m),
# x2.5 empirical bulking factor. Grouped by the parent form record (the plot).
shrubs <- read.csv(file.path(HABITAT_DIR, "branch-2__vegetation-shrubs.csv"),
                   check.names = FALSE, stringsAsFactors = FALSE) %>%
  clean_names() %>%
  mutate(volume = (x56_diameter_in_cm / 100) * x57_number * (x55_height_in_cm / 100)) %>%
  group_by(ec5_branch_owner_uuid) %>%
  summarise(shrub_volume = sum(volume, na.rm = TRUE) * 2.5, .groups = "drop")

# Understory cover: the field records a percent-cover CLASS like "10-20"; take
# the lower bound as a numeric proxy and average across quadrats within a plot.
understory <- read.csv(file.path(HABITAT_DIR, "branch-5__understory.csv"),
                       check.names = FALSE, stringsAsFactors = FALSE) %>%
  clean_names() %>%
  mutate(cover_low = as.numeric(sub("-.*", "", x32_percent_cover_cla))) %>%
  group_by(ec5_branch_owner_uuid) %>%
  summarise(understory_cover = mean(cover_low, na.rm = TRUE), .groups = "drop")

# Disturbance: presence/absence at the plot, inferred from whether any
# disturbance sub-record exists for that form.
disturb <- read.csv(file.path(HABITAT_DIR, "branch-3__disturbance-data.csv"),
                    check.names = FALSE, stringsAsFactors = FALSE) %>%
  clean_names() %>%
  group_by(ec5_branch_owner_uuid) %>%
  summarise(n_disturb_records = n(), .groups = "drop")

hab <- form %>%
  select(ec5_uuid, seg_id, field_stratum2, x20_dominant_landcove) %>%
  left_join(trees, by = c("ec5_uuid" = "ec5_branch_owner_uuid")) %>%
  left_join(shrubs, by = c("ec5_uuid" = "ec5_branch_owner_uuid")) %>%
  left_join(understory, by = c("ec5_uuid" = "ec5_branch_owner_uuid")) %>%
  left_join(disturb, by = c("ec5_uuid" = "ec5_branch_owner_uuid")) %>%
  mutate(
    tree_foliar_vol = ifelse(is.na(tree_foliar_vol), 0, tree_foliar_vol),
    shrub_volume = ifelse(is.na(shrub_volume), 0, shrub_volume),
    understory_cover = ifelse(is.na(understory_cover), 0, understory_cover),
    disturb_present = as.integer(!is.na(n_disturb_records) & n_disturb_records > 0)
  )

# One plot can have several form records; average continuous vars and take the
# max (any) of the disturbance flag to get a single row per segment.
hab_seg <- hab %>%
  group_by(seg_id, field_stratum2) %>%
  summarise(
    tree_foliar_vol = mean(tree_foliar_vol, na.rm = TRUE),
    shrub_volume = mean(shrub_volume, na.rm = TRUE),
    understory_cover = mean(understory_cover, na.rm = TRUE),
    disturb_present = as.integer(any(disturb_present == 1)),
    .groups = "drop"
  )

dat <- er23_full %>%
  rename(seg_id = Transect_Name_2) %>%
  inner_join(hab_seg, by = "seg_id") %>%
  mutate(
    is_adaptive = seg_id %in% adaptive_segs,
    field_stratum2 = factor(field_stratum2, levels = c("Grassland", "Agri"))
  )

write.csv(dat, file.path(INTERMEDIATE_DIR, "habitat_bird_segment.csv"), row.names = FALSE)

# ---- 3) Pre-registered competing model set (<=2 terms) ---------------------

model_formulas_pa <- list(
  null = PA ~ 1,
  disturb_present = PA ~ disturb_present,
  field_stratum2 = PA ~ field_stratum2,
  tree_foliar_vol = PA ~ tree_foliar_vol,
  shrub_volume = PA ~ shrub_volume,
  understory_cover = PA ~ understory_cover,
  disturb_field_stratum2 = PA ~ disturb_present + field_stratum2
)
model_formulas_er <- list(
  null = n_wbb ~ 1,
  disturb_present = n_wbb ~ disturb_present,
  field_stratum2 = n_wbb ~ field_stratum2,
  tree_foliar_vol = n_wbb ~ tree_foliar_vol,
  shrub_volume = n_wbb ~ shrub_volume,
  understory_cover = n_wbb ~ understory_cover,
  disturb_field_stratum2 = n_wbb ~ disturb_present + field_stratum2
)
model_complexity <- c(
  null = 0, disturb_present = 1, field_stratum2 = 1, tree_foliar_vol = 1,
  shrub_volume = 1, understory_cover = 1, disturb_field_stratum2 = 2
)

# Small-sample corrected AIC. With ~66 segments and few positives, AICc is
# preferred over AIC; the correction term inflates the penalty as k approaches n.
aicc <- function(fit) {
  k <- length(coef(fit))
  n <- nobs(fit)
  AIC(fit) + (2 * k * (k + 1)) / max(n - k - 1, 1)
}

# Fit the whole candidate set for one response (PA = binomial, ER = Poisson w/
# effort offset) and flag the AICc winner (simpler model wins within Δ2).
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
write.csv(pa_res$table, file.path(OUTPUT_DIR, "03_habitat_PA_models.csv"), row.names = FALSE)
write.csv(er_res$table, file.path(OUTPUT_DIR, "03_habitat_ER_models.csv"), row.names = FALSE)

pa_best_name <- pa_res$table$model[pa_res$table$selected][1]
er_best_name <- er_res$table$model[er_res$table$selected][1]

# Coefficient tables for the selected model of each response
coef_tab <- function(fit) {
  if (is.null(fit)) return(NULL)
  cf <- summary(fit)$coefficients
  data.frame(term = rownames(cf), estimate = cf[, 1], se = cf[, 2], p = cf[, 4],
             stringsAsFactors = FALSE)
}
pa_coef <- coef_tab(pa_res$fits[[pa_best_name]])
er_coef <- coef_tab(er_res$fits[[er_best_name]])
if (!is.null(pa_coef)) write.csv(pa_coef, file.path(OUTPUT_DIR, "03_habitat_PA_best_coefs.csv"), row.names = FALSE)
if (!is.null(er_coef)) write.csv(er_coef, file.path(OUTPUT_DIR, "03_habitat_ER_best_coefs.csv"), row.names = FALSE)

# ---- 4) Spatial autocorrelation (Moran's I) on PA and best-model residuals -

seg_xy <- read.csv(file.path(INTERMEDIATE_DIR, "segment_centroids.csv"), stringsAsFactors = FALSE)

# Generic Moran's I on any vector of segment-level values (raw PA, or model
# residuals) using k-nearest-neighbour binary spatial weights. Returns observed
# vs expected I; observed ≈ expected means no leftover spatial autocorrelation.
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
write.csv(moran_tab, file.path(OUTPUT_DIR, "03_habitat_moran.csv"), row.names = FALSE)

# ---- 5) Summary --------------------------------------------------------------

summ <- c(
  "# Habitat drivers (Winter 2023-2024, segment level)",
  "",
  paste0("- Segments with habitat + bird data: ", nrow(dat),
         " (design: ", sum(!dat$is_adaptive), "; adaptive-cluster: ", sum(dat$is_adaptive), ")"),
  paste0("- WBB-positive segments: ", sum(dat$PA)),
  "",
  "Grassland/Agri here (`field_stratum2`) is derived from the habitat form's own",
  "field-recorded dominant land cover, NOT the design `stratum2` used in 01/02/04,",
  "so adaptive-cluster segments (outside the design lists) can be classified too.",
  "",
  "Competing set capped at <=2 predictor terms (only ~8 WBB-positive segments);",
  "treat results as exploratory / hypothesis-generating.",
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
  "Full candidate tables: `03_habitat_PA_models.csv`, `03_habitat_ER_models.csv`.",
  "Best-model coefficients: `03_habitat_PA_best_coefs.csv`, `03_habitat_ER_best_coefs.csv`.",
  "Moran's I: `03_habitat_moran.csv`."
)
writeLines(summ, file.path(OUTPUT_DIR, "03_habitat_summary.md"))
message("Habitat drivers done. n segments = ", nrow(dat))
