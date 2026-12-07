# =============================================================================
# 06_population_projection.R — density × habitat area population projection
# =============================================================================
# 1. Subtract unsuitable masks from study blocks
# 2. Stratify remaining area: kharif_ag == 1 → Agri, else Grassland
# 3. N = D_stratum × A_stratum (pooled map; year-wise tables)
# 4. Map pooled N_hat on intersecting Jaisalmer 500 m cells
# Run separately for sampled and extrapolation blocks.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(sf)
  library(terra)
})

source("Cursor_repo/config.R")
ensure_dirs()

ANALYSIS_CRS <- "EPSG:32642"
CELL_KM2_FACTOR <- 1e-6  # m² → km²

# --- helpers -----------------------------------------------------------------

read_blocks <- function(path, label) {
  b <- st_read(path, quiet = TRUE)
  if (is.na(st_crs(b))) {
    st_crs(b) <- ANALYSIS_CRS
  } else {
    b <- st_transform(b, ANALYSIS_CRS)
  }
  b$block_set <- label
  b
}

# Binary presence: only explicit 1 counts (nodata/0 → absent).
as_presence01 <- function(r) {
  x <- terra::ifel(is.na(r), 0, r)
  terra::ifel(x == 1, 1L, 0L)
}

# Crop → resample (or project) to template; return 0/1 presence.
align_mask <- function(path, template) {
  r <- terra::rast(path)
  r <- terra::crop(r, terra::ext(template), snap = "out")
  if (!terra::same.crs(r, template)) {
    r <- terra::project(r, template, method = "near")
  } else {
    r <- terra::resample(r, template, method = "near")
  }
  as_presence01(r)
}

build_habitat <- function(blocks_sf) {
  bb <- terra::ext(terra::vect(blocks_sf))
  template <- terra::rast(
    extent = bb,
    resolution = POP_ANALYSIS_RES_M,
    crs = ANALYSIS_CRS
  )
  template[] <- 0

  message("  aligning masks …")
  mask_stack <- lapply(names(MASK_TIFS), function(nm) {
    message("    ", nm)
    align_mask(MASK_TIFS[[nm]], template)
  })
  unsuitable <- mask_stack[[1]]
  if (length(mask_stack) > 1L) {
    for (i in 2:length(mask_stack)) {
      unsuitable <- terra::ifel(unsuitable + mask_stack[[i]] > 0, 1L, 0L)
    }
  }

  message("  aligning kharif_ag …")
  agri <- align_mask(KHARIF_AG_TIF, template)

  inside <- terra::rasterize(
    terra::vect(blocks_sf), template,
    field = 1, background = 0, touches = TRUE
  )
  inside <- terra::ifel(is.na(inside), 0L, inside)

  suitable <- terra::ifel(inside == 1 & unsuitable == 0, 1L, 0L)
  agri_suit <- terra::ifel(suitable == 1 & agri == 1, 1L, 0L)
  grass_suit <- terra::ifel(suitable == 1 & agri == 0, 1L, 0L)
  unsuit_inside <- terra::ifel(inside == 1 & unsuitable == 1, 1L, 0L)

  list(
    template = template,
    cell_km2 = prod(terra::res(template)) * CELL_KM2_FACTOR,
    agri = agri_suit,
    grass = grass_suit,
    unsuitable = unsuit_inside,
    inside = inside
  )
}

area_by_block <- function(blocks_sf, habitat) {
  ids <- as.character(blocks_sf$ID_6km)
  # Unique integer IDs for rasterize
  blocks_sf$.rid <- seq_len(nrow(blocks_sf))
  rid_r <- terra::rasterize(
    terra::vect(blocks_sf), habitat$template,
    field = ".rid", background = NA, touches = TRUE
  )

  pix <- data.frame(
    rid = as.integer(terra::values(rid_r)[, 1]),
    agri = as.integer(terra::values(habitat$agri)[, 1]),
    grass = as.integer(terra::values(habitat$grass)[, 1]),
    unsuitable = as.integer(terra::values(habitat$unsuitable)[, 1])
  )
  pix <- pix[!is.na(pix$rid), , drop = FALSE]

  by_rid <- pix %>%
    group_by(rid) %>%
    summarise(
      A_agri_km2 = sum(agri, na.rm = TRUE) * habitat$cell_km2,
      A_grass_km2 = sum(grass, na.rm = TRUE) * habitat$cell_km2,
      A_unsuitable_km2 = sum(unsuitable, na.rm = TRUE) * habitat$cell_km2,
      .groups = "drop"
    )

  out <- data.frame(
    ID_6km = ids,
    rid = blocks_sf$.rid,
    stringsAsFactors = FALSE
  ) %>%
    left_join(by_rid, by = "rid") %>%
    mutate(
      A_agri_km2 = tidyr_replace_na(A_agri_km2),
      A_grass_km2 = tidyr_replace_na(A_grass_km2),
      A_unsuitable_km2 = tidyr_replace_na(A_unsuitable_km2),
      A_suitable_km2 = A_agri_km2 + A_grass_km2
    ) %>%
    select(ID_6km, A_grass_km2, A_agri_km2, A_suitable_km2, A_unsuitable_km2)

  total <- data.frame(
    ID_6km = "ALL",
    A_grass_km2 = sum(out$A_grass_km2),
    A_agri_km2 = sum(out$A_agri_km2),
    A_suitable_km2 = sum(out$A_suitable_km2),
    A_unsuitable_km2 = sum(out$A_unsuitable_km2),
    stringsAsFactors = FALSE
  )
  bind_rows(out, total)
}

# Avoid hard dependency on tidyr
tidyr_replace_na <- function(x) {
  x[is.na(x)] <- 0
  x
}

project_n <- function(area_all, dens) {
  # area_all: single-row ALL areas; dens: density table with season, stratum2
  a_g <- area_all$A_grass_km2[1]
  a_a <- area_all$A_agri_km2[1]
  seasons <- unique(dens$season)
  rows <- list()
  for (s in seasons) {
    dg <- dens[dens$season == s & dens$stratum2 == "Grassland", , drop = FALSE]
    da <- dens[dens$season == s & dens$stratum2 == "Agri", , drop = FALSE]
    if (nrow(dg) != 1L || nrow(da) != 1L) {
      stop("Missing density for season=", s)
    }
    rows[[length(rows) + 1L]] <- data.frame(
      season = s,
      stratum2 = "Grassland",
      area_km2 = a_g,
      density_per_km2 = dg$density_per_km2,
      N = a_g * dg$density_per_km2,
      N_lcl = a_g * dg$density_lcl,
      N_ucl = a_g * dg$density_ucl,
      stringsAsFactors = FALSE
    )
    rows[[length(rows) + 1L]] <- data.frame(
      season = s,
      stratum2 = "Agri",
      area_km2 = a_a,
      density_per_km2 = da$density_per_km2,
      N = a_a * da$density_per_km2,
      N_lcl = a_a * da$density_lcl,
      N_ucl = a_a * da$density_ucl,
      stringsAsFactors = FALSE
    )
    rows[[length(rows) + 1L]] <- data.frame(
      season = s,
      stratum2 = "Total",
      area_km2 = a_g + a_a,
      density_per_km2 = NA_real_,
      N = a_g * dg$density_per_km2 + a_a * da$density_per_km2,
      N_lcl = a_g * dg$density_lcl + a_a * da$density_lcl,
      N_ucl = a_g * dg$density_ucl + a_a * da$density_ucl,
      stringsAsFactors = FALSE
    )
  }
  bind_rows(rows)
}

map_500m <- function(blocks_sf, habitat, dens_pooled, block_set) {
  message("  loading Jaisalmer 500 m grid …")
  grid <- st_read(JAISALMER_500M_SHP, quiet = TRUE)
  grid <- st_transform(grid, ANALYSIS_CRS)
  hits <- lengths(st_intersects(grid, blocks_sf)) > 0
  grid <- grid[hits, , drop = FALSE]
  message("  intersecting cells: ", nrow(grid))
  if (nrow(grid) == 0L) stop("No 500 m cells intersect blocks for ", block_set)

  grid$.cid <- seq_len(nrow(grid))
  cid_r <- terra::rasterize(
    terra::vect(grid), habitat$template,
    field = ".cid", background = NA, touches = TRUE
  )

  pix <- data.frame(
    cid = as.integer(terra::values(cid_r)[, 1]),
    agri = as.integer(terra::values(habitat$agri)[, 1]),
    grass = as.integer(terra::values(habitat$grass)[, 1]),
    unsuitable = as.integer(terra::values(habitat$unsuitable)[, 1])
  )
  pix <- pix[!is.na(pix$cid), , drop = FALSE]

  by_cid <- pix %>%
    group_by(cid) %>%
    summarise(
      A_agri_km2 = sum(agri, na.rm = TRUE) * habitat$cell_km2,
      A_grass_km2 = sum(grass, na.rm = TRUE) * habitat$cell_km2,
      A_unsuitable_km2 = sum(unsuitable, na.rm = TRUE) * habitat$cell_km2,
      .groups = "drop"
    )

  d_g <- dens_pooled$density_per_km2[dens_pooled$stratum2 == "Grassland"]
  d_a <- dens_pooled$density_per_km2[dens_pooled$stratum2 == "Agri"]

  att <- st_drop_geometry(grid) %>%
    mutate(cid = .cid) %>%
    left_join(by_cid, by = "cid") %>%
    mutate(
      A_agri_km2 = tidyr_replace_na(A_agri_km2),
      A_grass_km2 = tidyr_replace_na(A_grass_km2),
      A_unsuitable_km2 = tidyr_replace_na(A_unsuitable_km2),
      A_suitable_km2 = A_agri_km2 + A_grass_km2,
      N_hat = A_grass_km2 * d_g + A_agri_km2 * d_a,
      block_set = block_set
    ) %>%
    select(-cid, -.cid)

  st_sf(att, geometry = st_geometry(grid))
}

fmt_n <- function(m, l, u) sprintf("%.1f (%.1f–%.1f)", m, l, u)

run_block_set <- function(path, label) {
  message("=== ", label, " ===")
  blocks <- read_blocks(path, label)
  message("  blocks: ", nrow(blocks))

  habitat <- build_habitat(blocks)
  area_tab <- area_by_block(blocks, habitat)
  area_tab$block_set <- label

  dens <- read.csv(DENSITY_STRATUM_CSV, stringsAsFactors = FALSE)
  area_all <- area_tab[area_tab$ID_6km == "ALL", , drop = FALSE]
  n_tab <- project_n(area_all, dens)
  n_tab$block_set <- label

  dens_pooled <- dens[dens$season == "pooled", , drop = FALSE]
  map_sf <- map_500m(blocks, habitat, dens_pooled, label)

  list(area = area_tab, totals = n_tab, map = map_sf)
}

# --- main --------------------------------------------------------------------

if (!file.exists(DENSITY_STRATUM_CSV)) {
  stop("Missing density table: ", DENSITY_STRATUM_CSV, " — run 02_density_yearwise.R first.")
}

sampled <- run_block_set(SAMPLED_BLOCKS_GJ, "sampled")
extrap <- run_block_set(EXTRAPOLATION_BLOCKS_GJ, "extrapolation")

write.csv(
  sampled$area,
  file.path(OUTPUT_DIR, "06_population_projection_habitat_area_sampled.csv"),
  row.names = FALSE
)
write.csv(
  extrap$area,
  file.path(OUTPUT_DIR, "06_population_projection_habitat_area_extrapolation.csv"),
  row.names = FALSE
)
write.csv(
  sampled$totals,
  file.path(OUTPUT_DIR, "06_population_projection_totals_sampled.csv"),
  row.names = FALSE
)
write.csv(
  extrap$totals,
  file.path(OUTPUT_DIR, "06_population_projection_totals_extrapolation.csv"),
  row.names = FALSE
)

gpkg_s <- file.path(OUTPUT_DIR, "06_population_projection_500m_sampled.gpkg")
gpkg_e <- file.path(OUTPUT_DIR, "06_population_projection_500m_extrapolation.gpkg")
if (file.exists(gpkg_s)) unlink(gpkg_s)
if (file.exists(gpkg_e)) unlink(gpkg_e)
st_write(sampled$map, gpkg_s, quiet = TRUE)
st_write(extrap$map, gpkg_e, quiet = TRUE)

# Also write attribute CSVs for easy inspection
write.csv(
  st_drop_geometry(sampled$map),
  file.path(OUTPUT_DIR, "06_population_projection_500m_sampled.csv"),
  row.names = FALSE
)
write.csv(
  st_drop_geometry(extrap$map),
  file.path(OUTPUT_DIR, "06_population_projection_500m_extrapolation.csv"),
  row.names = FALSE
)

# --- summary markdown --------------------------------------------------------
pool_row <- function(tab, stratum) {
  tab[tab$season == "pooled" & tab$stratum2 == stratum, , drop = FALSE]
}

s_area <- sampled$area[sampled$area$ID_6km == "ALL", ]
e_area <- extrap$area[extrap$area$ID_6km == "ALL", ]
s_tot <- pool_row(sampled$totals, "Total")
e_tot <- pool_row(extrap$totals, "Total")
s_g <- pool_row(sampled$totals, "Grassland")
s_a <- pool_row(sampled$totals, "Agri")
e_g <- pool_row(extrap$totals, "Grassland")
e_a <- pool_row(extrap$totals, "Agri")

lines <- c(
  "# Population projection (density × habitat area)",
  "",
  "Unsuitable area removed using masks: irrigated_ag, rocky, settlement, undulating, water.",
  "Remaining area stratified with `kharif_ag.tif` (1 = Agri, else Grassland).",
  "Densities from AIC/parsimony-best null detection function (pooled ESW);",
  "pooled densities drive the 500 m maps; year-wise densities are tabulated only.",
  "",
  "## Pooled densities (birds / km²)",
  "",
  "- Grassland: 3.294 (2.11–5.14)",
  "- Agri: 1.308 (0.73–2.34)",
  "",
  "## Sampled blocks",
  "",
  paste0("- Suitable Grassland: ", round(s_area$A_grass_km2, 2), " km²"),
  paste0("- Suitable Agri: ", round(s_area$A_agri_km2, 2), " km²"),
  paste0("- Unsuitable (masked): ", round(s_area$A_unsuitable_km2, 2), " km²"),
  paste0("- N Grassland: ", fmt_n(s_g$N, s_g$N_lcl, s_g$N_ucl)),
  paste0("- N Agri: ", fmt_n(s_a$N, s_a$N_lcl, s_a$N_ucl)),
  paste0("- **N Total: ", fmt_n(s_tot$N, s_tot$N_lcl, s_tot$N_ucl), "**"),
  paste0("- 500 m cells mapped: ", nrow(sampled$map)),
  "",
  "## Extrapolation blocks",
  "",
  paste0("- Suitable Grassland: ", round(e_area$A_grass_km2, 2), " km²"),
  paste0("- Suitable Agri: ", round(e_area$A_agri_km2, 2), " km²"),
  paste0("- Unsuitable (masked): ", round(e_area$A_unsuitable_km2, 2), " km²"),
  paste0("- N Grassland: ", fmt_n(e_g$N, e_g$N_lcl, e_g$N_ucl)),
  paste0("- N Agri: ", fmt_n(e_a$N, e_a$N_lcl, e_a$N_ucl)),
  paste0("- **N Total: ", fmt_n(e_tot$N, e_tot$N_lcl, e_tot$N_ucl), "**"),
  paste0("- 500 m cells mapped: ", nrow(extrap$map)),
  "",
  "## Outputs",
  "",
  "- `06_population_projection_habitat_area_*.csv`",
  "- `06_population_projection_totals_*.csv` (pooled + year-wise)",
  "- `06_population_projection_500m_*.gpkg` / `.csv` (pooled densities)"
)
writeLines(lines, file.path(OUTPUT_DIR, "06_population_projection_summary.md"))

message("Population projection done.")
message(
  "Sampled N_pooled=", round(s_tot$N, 1),
  "; Extrapolation N_pooled=", round(e_tot$N, 1)
)
