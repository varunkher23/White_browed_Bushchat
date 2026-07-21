# =============================================================================
# 00_prepare_data.R — build all analysis intermediates from the raw survey data
# =============================================================================
# INPUT : BirdData RDS (long-format line-transect records) + the 500 m grid
#         shapefile (for landcover + centroids), plus the design in config.R.
# OUTPUT (intermediates/):
#   site_covariates_all.csv  site-level stratum2/stratum_prot/landcover3
#   effort.csv               one row per site-season-visit (survey KEY)
#   occupancy_long.csv       detection history (y = 1/0 per visit) for 01 & 04
#   segment_ER.csv           segment-season counts + effort for density/habitat
#   distance_flat.rds        dht2-style flatfile (all samples, zeros included)
#   wbb_detections.rds       one row per WBB detection with perpendicular distance
#   bird_analysis.rds        the filtered analysis data frame
#   site_centroids.csv       site centroids (Moran's I in 01)
#   segment_centroids.csv    segment centroids (Moran's I in 03/03b)
# OUTPUT (outputs/): 00_site_classification.csv, 00_prepare_summary.md
# Run first — every other script reads these files.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(sf)
})

source("Cursor_repo/config.R")
ensure_dirs()

message("Loading bird RDS...")
raw <- readRDS(BIRD_RDS)

# --- Landcover lookup: dominant class per grid ------------------------------
# A grid can contain multiple landcover polygons; take the most frequent class
# as the grid's landcover3 code (CL = cropland, RL/RG = restored land/grassland, etc.).
grid <- st_read(GRID_SHP, quiet = TRUE)
lc_tab <- grid %>%
  st_drop_geometry() %>%
  group_by(ID) %>%
  summarise(landcover3 = names(sort(table(Land_cover), decreasing = TRUE))[1], .groups = "drop")
grid_lc_lookup <- setNames(lc_tab$landcover3, lc_tab$ID)

# Site-level covariate table for the whole design (see build_site_covariates in config.R)
site_covars <- build_site_covariates(grid_lc_lookup)
write.csv(site_covars, file.path(INTERMEDIATE_DIR, "site_covariates_all.csv"), row.names = FALSE)

# --- Restrict to the analysis frame -----------------------------------------
# Desert National Park (dnp), line transects, the four study winters, with a
# real segment name (drop trial runs and unparseable "NA_NA" placeholders).
dat <- raw %>%
  filter(
    Site_Name == "dnp",
    method == "line",
    Survey_Season %in% WINTER_SEASONS,
    !is.na(Transect_Name_2),
    !grepl("trial|NA_NA", Transect_Name_2)
  )

# Some records carry an explicit Season column; keep only Winter (or NA) to
# exclude any rows mislabelled into a winter survey season.
if ("Season" %in% names(dat)) {
  dat <- dat %>% filter(is.na(Season) | Season == "Winter")
}

dat <- dat %>%
  mutate(
    Transect_Name_2 = as.character(Transect_Name_2),
    Transect_Name = as.character(Transect_Name),
    Survey_Season = as.character(Survey_Season),
    Length = as.numeric(Length),
    # Missing/zero transect length -> assume the standard 0.5 km (500 m) transect.
    Length = ifelse(is.na(Length) | Length <= 0, 0.5, Length),
    # Effort UNIT FIX: some rows store length in metres (~450–510) rather than
    # km. Anything > 2 can't be a km transect here, so convert m -> km.
    Length = ifelse(Length > 2, Length / 1000, Length),
    Number = as.numeric(Number),        # flock/group size for a detection
    distance = as.numeric(distance)     # perpendicular distance (m) for distance sampling
  )

# Keep primary-design segments plus any season-specific supplemental sites
# (config.R rules), then collapse segments to analysis sites.
keep <- mapply(
  keep_segment,
  dat$Transect_Name_2,
  dat$Survey_Season,
  USE.NAMES = FALSE
)
dat <- dat[keep, , drop = FALSE]
dat$analysis_site <- assign_analysis_site(dat$Transect_Name_2)

# Attach site covariates; drop any site not represented in the design table.
dat <- dat %>%
  filter(analysis_site %in% site_covars$analysis_site) %>%
  left_join(site_covars, by = "analysis_site")

message("Rows after filter: ", nrow(dat))
message("Sites: ", paste(sort(unique(dat$analysis_site)), collapse = ", "))

# --- Survey effort table ----------------------------------------------------
# KEY uniquely identifies one survey walk. Each distinct KEY at a site-season is
# numbered as a repeat "visit" — the replicate dimension occupancy models need.
effort <- dat %>%
  select(KEY, Transect_Name, Transect_Name_2, analysis_site, Survey_Season, Length,
         stratum2, stratum_prot, landcover3) %>%
  distinct() %>%
  group_by(analysis_site, Survey_Season) %>%
  mutate(visit = row_number()) %>%
  ungroup()

write.csv(effort, file.path(INTERMEDIATE_DIR, "effort.csv"), row.names = FALSE)

# --- Occupancy detection histories ------------------------------------------
# Detection = 1 if the focal species was recorded on that survey KEY, else 0.
wbb_keys <- dat %>%
  filter(Species == SPECIES) %>%
  group_by(KEY) %>%
  summarise(wbb_n = sum(Number, na.rm = TRUE), .groups = "drop")

# Left-join onto effort so surveys with no WBB record become genuine zeros.
occ_long <- effort %>%
  left_join(wbb_keys, by = "KEY") %>%
  mutate(y = ifelse(!is.na(wbb_n) & wbb_n > 0, 1L, 0L))

write.csv(occ_long, file.path(INTERMEDIATE_DIR, "occupancy_long.csv"), row.names = FALSE)

# --- Segment-level encounter-rate / density table ---------------------------
# Effort summed per segment-season (km walked across all visits).
seg_effort <- effort %>%
  group_by(Transect_Name_2, analysis_site, Survey_Season, stratum2, stratum_prot, landcover3) %>%
  summarise(
    n_surveys = n(),
    effort_km = sum(Length, na.rm = TRUE),
    .groups = "drop"
  )

# WBB individuals counted per segment-season (n_wbb) and number of records (n_obs).
wbb_seg <- dat %>%
  filter(Species == SPECIES) %>%
  group_by(Transect_Name_2, Survey_Season) %>%
  summarise(
    n_wbb = sum(Number, na.rm = TRUE),
    n_obs = n(),
    .groups = "drop"
  )

# Combine: segments with no detections get n_wbb = 0. ER = birds/km; PA = 1/0.
er_table <- seg_effort %>%
  left_join(wbb_seg, by = c("Transect_Name_2", "Survey_Season")) %>%
  mutate(
    n_wbb = ifelse(is.na(n_wbb), 0, n_wbb),
    n_obs = ifelse(is.na(n_obs), 0, n_obs),
    ER = n_wbb / effort_km,
    PA = as.integer(n_wbb > 0)
  )

write.csv(er_table, file.path(INTERMEDIATE_DIR, "segment_ER.csv"), row.names = FALSE)

# --- Distance-sampling data --------------------------------------------------
# One row per WBB detection with a valid perpendicular distance. Column names
# (Region.Label/Area/Sample.Label/Effort/size/distance/object) follow the
# conventions expected by the Distance package.
wbb_det <- dat %>%
  filter(Species == SPECIES, !is.na(distance)) %>%
  mutate(
    Sample.Label = paste(Transect_Name_2, KEY, sep = "__"),
    Region.Label = "Thar",
    Area = 1,
    size = Number,
    Effort = Length
  ) %>%
  as.data.frame()
wbb_det$object <- seq_len(nrow(wbb_det))
wbb_det <- wbb_det %>%
  select(
    Region.Label, Area, Sample.Label, Effort, size, distance, object,
    Transect_Name_2, analysis_site, Survey_Season,
    stratum2, stratum_prot, landcover3, KEY
  )

# Every surveyed sample (transect walk), INCLUDING those with no detection, so
# dht2-style abundance estimation sees the true zeros. Joined to detections
# many-to-many because one sample can hold several detections.
all_samples <- effort %>%
  mutate(
    Sample.Label = paste(Transect_Name_2, KEY, sep = "__"),
    Region.Label = "Thar",
    Area = 1,
    Effort = Length
  ) %>%
  select(Region.Label, Area, Sample.Label, Effort, Transect_Name_2, analysis_site,
         Survey_Season, stratum2, stratum_prot, landcover3, KEY)

ds_flat <- all_samples %>%
  left_join(
    wbb_det %>% select(Sample.Label, size, distance, object),
    by = "Sample.Label",
    relationship = "many-to-many"
  )

saveRDS(ds_flat, file.path(INTERMEDIATE_DIR, "distance_flat.rds"))
saveRDS(wbb_det, file.path(INTERMEDIATE_DIR, "wbb_detections.rds"))
saveRDS(dat, file.path(INTERMEDIATE_DIR, "bird_analysis.rds"))

# --- Spatial centroids for Moran's I ----------------------------------------
# Site centroids: dissolve all polygons of a parent grid, then take the centroid.
cent <- grid %>%
  mutate(parent = ID) %>%
  group_by(parent) %>%
  summarise(geometry = st_union(geometry), .groups = "drop") %>%
  st_centroid()

# Mix sites: centroid of the union of their member segments (not a whole grid).
mix_cent_list <- lapply(names(MIX_SEGMENTS), function(nm) {
  segs <- MIX_SEGMENTS[[nm]]
  gseg <- grid %>% filter(ID2 %in% segs)
  if (nrow(gseg) == 0) return(NULL)
  pt <- st_centroid(st_union(st_geometry(gseg)))
  data.frame(analysis_site = nm, lon = st_coordinates(pt)[1], lat = st_coordinates(pt)[2])
})
mix_cents <- bind_rows(mix_cent_list)

parent_cents <- cent %>%
  mutate(
    lon = st_coordinates(geometry)[, 1],
    lat = st_coordinates(geometry)[, 2],
    analysis_site = parent
  ) %>%
  st_drop_geometry() %>%
  select(analysis_site, lon, lat)

site_xy <- bind_rows(mix_cents, parent_cents) %>%
  filter(analysis_site %in% unique(dat$analysis_site)) %>%
  distinct(analysis_site, .keep_all = TRUE)

write.csv(site_xy, file.path(INTERMEDIATE_DIR, "site_centroids.csv"), row.names = FALSE)

# Segment-level centroids (Transect_Name_2) for habitat/vegetation Moran's I (items 2/3).
# Covers every surveyed segment, including ones outside the stratified design
# (e.g. adaptive-cluster grids), since habitat association is not restricted to `dat`.
seg_pts <- st_centroid(grid)
seg_cent <- data.frame(
  seg_id = as.character(grid$ID2),
  lon = st_coordinates(seg_pts)[, 1],
  lat = st_coordinates(seg_pts)[, 2],
  stringsAsFactors = FALSE
) %>%
  distinct(seg_id, .keep_all = TRUE)

write.csv(seg_cent, file.path(INTERMEDIATE_DIR, "segment_centroids.csv"), row.names = FALSE)

# --- Reporting: which sites/classes actually entered the analysis -----------
used_sites <- site_covars %>%
  filter(analysis_site %in% unique(dat$analysis_site)) %>%
  arrange(stratum2, stratum_prot, landcover3, analysis_site)
write.csv(used_sites, file.path(OUTPUT_DIR, "00_site_classification.csv"), row.names = FALSE)

summary_md <- c(
  "# Data preparation summary",
  "",
  paste0("- Bird rows (analysis): ", nrow(dat)),
  paste0("- Analysis sites: ", n_distinct(dat$analysis_site)),
  paste0("- Segments: ", n_distinct(dat$Transect_Name_2)),
  paste0("- Winters: ", paste(WINTER_SEASONS, collapse = ", ")),
  "",
  "## Sites by stratum2",
  paste0("- ", names(table(used_sites$stratum2)), ": ", as.integer(table(used_sites$stratum2)), collapse = "\n"),
  "",
  "## Sites by stratum_prot",
  paste0("- ", names(table(used_sites$stratum_prot)), ": ", as.integer(table(used_sites$stratum_prot)), collapse = "\n"),
  "",
  "## Sites by landcover3",
  paste0("- ", names(table(used_sites$landcover3)), ": ", as.integer(table(used_sites$landcover3)), collapse = "\n"),
  "",
  "See `outputs/00_site_classification.csv`."
)
writeLines(summary_md, file.path(OUTPUT_DIR, "00_prepare_summary.md"))

message("Done. Intermediates written to ", INTERMEDIATE_DIR)
