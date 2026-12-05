# =============================================================================
# 00_prepare_data.R — build analysis intermediates from raw survey + grid
# =============================================================================
# Outputs intermediates/ for 01–05. Run first.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(sf)
})

source("Cursor_repo/config.R")
ensure_dirs()

message("Loading bird RDS...")
raw <- readRDS(BIRD_RDS)

# Dominant landcover per parent grid
grid <- st_read(GRID_SHP, quiet = TRUE)
lc_tab <- grid %>%
  st_drop_geometry() %>%
  group_by(ID) %>%
  summarise(landcover3 = names(which.max(table(Land_cover))), .groups = "drop")
grid_lc_lookup <- setNames(lc_tab$landcover3, lc_tab$ID)

site_covars <- build_site_covariates(grid_lc_lookup)
write.csv(site_covars, file.path(INTERMEDIATE_DIR, "site_covariates_all.csv"), row.names = FALSE)

# Analysis frame: DNP line transects, study winters, real segment names
dat <- raw %>%
  filter(
    Site_Name == "dnp",
    method == "line",
    Survey_Season %in% WINTER_SEASONS,
    !is.na(Transect_Name_2),
    !grepl("trial|NA_NA", Transect_Name_2)
  )
if ("Season" %in% names(dat)) {
  dat <- dat %>% filter(is.na(Season) | Season == "Winter")
}

dat <- dat %>%
  mutate(
    Transect_Name_2 = as.character(Transect_Name_2),
    Transect_Name = as.character(Transect_Name),
    Survey_Season = as.character(Survey_Season),
    Length = as.numeric(Length),
    Length = ifelse(is.na(Length) | Length <= 0, 0.5, Length),
    Length = ifelse(Length > 2, Length / 1000, Length), # m → km when stored in metres
    Number = as.numeric(Number),
    distance = as.numeric(distance)
  )

keep <- mapply(keep_segment, dat$Transect_Name_2, dat$Survey_Season, USE.NAMES = FALSE)
dat <- dat[keep, , drop = FALSE]
dat$analysis_site <- assign_analysis_site(dat$Transect_Name_2)
dat <- dat %>%
  filter(analysis_site %in% site_covars$analysis_site) %>%
  left_join(site_covars, by = "analysis_site")

message("Rows after filter: ", nrow(dat),
        "; sites: ", paste(sort(unique(dat$analysis_site)), collapse = ", "))

# Survey effort: one row per KEY, visit numbered within site-season
effort <- dat %>%
  select(KEY, Transect_Name, Transect_Name_2, analysis_site, Survey_Season, Length,
         stratum2, stratum_prot, landcover3) %>%
  distinct() %>%
  group_by(analysis_site, Survey_Season) %>%
  mutate(visit = row_number()) %>%
  ungroup()
write.csv(effort, file.path(INTERMEDIATE_DIR, "effort.csv"), row.names = FALSE)

# Occupancy detection history
wbb_keys <- dat %>%
  filter(Species == SPECIES) %>%
  group_by(KEY) %>%
  summarise(wbb_n = sum(Number, na.rm = TRUE), .groups = "drop")
occ_long <- effort %>%
  left_join(wbb_keys, by = "KEY") %>%
  mutate(y = as.integer(!is.na(wbb_n) & wbb_n > 0))
write.csv(occ_long, file.path(INTERMEDIATE_DIR, "occupancy_long.csv"), row.names = FALSE)

# Segment × season encounter rate
seg_effort <- effort %>%
  group_by(Transect_Name_2, analysis_site, Survey_Season, stratum2, stratum_prot, landcover3) %>%
  summarise(n_surveys = n(), effort_km = sum(Length, na.rm = TRUE), .groups = "drop")
wbb_seg <- dat %>%
  filter(Species == SPECIES) %>%
  group_by(Transect_Name_2, Survey_Season) %>%
  summarise(n_wbb = sum(Number, na.rm = TRUE), n_obs = n(), .groups = "drop")
er_table <- seg_effort %>%
  left_join(wbb_seg, by = c("Transect_Name_2", "Survey_Season")) %>%
  mutate(
    n_wbb = ifelse(is.na(n_wbb), 0, n_wbb),
    n_obs = ifelse(is.na(n_obs), 0, n_obs),
    ER = n_wbb / effort_km,
    PA = as.integer(n_wbb > 0)
  )
write.csv(er_table, file.path(INTERMEDIATE_DIR, "segment_ER.csv"), row.names = FALSE)

# Distance-sampling flatfile (samples + detections, zeros kept)
wbb_det <- dat %>%
  filter(Species == SPECIES, !is.na(distance)) %>%
  mutate(
    Sample.Label = paste(Transect_Name_2, KEY, sep = "__"),
    Region.Label = "Thar", Area = 1, size = Number, Effort = Length
  ) %>%
  as.data.frame()
wbb_det$object <- seq_len(nrow(wbb_det))
wbb_det <- wbb_det %>%
  select(Region.Label, Area, Sample.Label, Effort, size, distance, object,
         Transect_Name_2, analysis_site, Survey_Season,
         stratum2, stratum_prot, landcover3, KEY)

all_samples <- effort %>%
  mutate(
    Sample.Label = paste(Transect_Name_2, KEY, sep = "__"),
    Region.Label = "Thar", Area = 1, Effort = Length
  ) %>%
  select(Region.Label, Area, Sample.Label, Effort, Transect_Name_2, analysis_site,
         Survey_Season, stratum2, stratum_prot, landcover3, KEY)

ds_flat <- all_samples %>%
  left_join(
    wbb_det %>% select(Sample.Label, size, distance, object),
    by = "Sample.Label", relationship = "many-to-many"
  )

saveRDS(ds_flat, file.path(INTERMEDIATE_DIR, "distance_flat.rds"))
saveRDS(wbb_det, file.path(INTERMEDIATE_DIR, "wbb_detections.rds"))
saveRDS(dat, file.path(INTERMEDIATE_DIR, "bird_analysis.rds"))

# Centroids for Moran's I
cent <- grid %>%
  group_by(parent = ID) %>%
  summarise(geometry = st_union(geometry), .groups = "drop") %>%
  st_centroid()

mix_cents <- bind_rows(lapply(names(MIX_SEGMENTS), function(nm) {
  gseg <- grid %>% filter(ID2 %in% MIX_SEGMENTS[[nm]])
  if (nrow(gseg) == 0) return(NULL)
  pt <- st_centroid(st_union(st_geometry(gseg)))
  data.frame(analysis_site = nm,
             lon = st_coordinates(pt)[1], lat = st_coordinates(pt)[2])
}))

parent_cents <- cent %>%
  mutate(lon = st_coordinates(geometry)[, 1], lat = st_coordinates(geometry)[, 2],
         analysis_site = parent) %>%
  st_drop_geometry() %>%
  select(analysis_site, lon, lat)

site_xy <- bind_rows(mix_cents, parent_cents) %>%
  filter(analysis_site %in% unique(dat$analysis_site)) %>%
  distinct(analysis_site, .keep_all = TRUE)
write.csv(site_xy, file.path(INTERMEDIATE_DIR, "site_centroids.csv"), row.names = FALSE)

seg_pts <- st_centroid(grid)
write.csv(
  data.frame(
    seg_id = as.character(grid$ID2),
    lon = st_coordinates(seg_pts)[, 1],
    lat = st_coordinates(seg_pts)[, 2],
    stringsAsFactors = FALSE
  ) %>% distinct(seg_id, .keep_all = TRUE),
  file.path(INTERMEDIATE_DIR, "segment_centroids.csv"),
  row.names = FALSE
)

# Site classification report
used_sites <- site_covars %>%
  filter(analysis_site %in% unique(dat$analysis_site)) %>%
  arrange(stratum2, stratum_prot, landcover3, analysis_site)
write.csv(used_sites, file.path(OUTPUT_DIR, "00_site_classification.csv"), row.names = FALSE)

tab_line <- function(x, label) {
  t <- table(x)
  c(paste0("## Sites by ", label),
    paste0("- ", names(t), ": ", as.integer(t)), "")
}
writeLines(c(
  "# Data preparation summary", "",
  paste0("- Bird rows (analysis): ", nrow(dat)),
  paste0("- Analysis sites: ", n_distinct(dat$analysis_site)),
  paste0("- Segments: ", n_distinct(dat$Transect_Name_2)),
  paste0("- Winters: ", paste(WINTER_SEASONS, collapse = ", ")), "",
  tab_line(used_sites$stratum2, "stratum2"),
  tab_line(used_sites$stratum_prot, "stratum_prot"),
  tab_line(used_sites$landcover3, "landcover3"),
  "See `outputs/00_site_classification.csv`."
), file.path(OUTPUT_DIR, "00_prepare_summary.md"))

message("Done. Intermediates → ", INTERMEDIATE_DIR)
