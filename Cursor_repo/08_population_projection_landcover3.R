# =============================================================================
# 08_population_projection_landcover3.R
# =============================================================================
# Model-based densities from best habitat ER GLMM (landcover3) × shared ESW
# from 02 null detection function: D = ER / (2 · ESW).
#
# Suitable area (masks removed), priority:
#   protected_grassland → PG
#   regenerating_agri   → RG
#   kharif_ag           → CL
#   else                → RL  (other grassland)
#
# Pooled-only N + 500 m maps for sampled and extrapolation blocks.
# Keeps 06 Grassland/Agri projection unchanged.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(sf)
  library(terra)
  library(lme4)
})

source("Cursor_repo/config.R")
ensure_dirs()

ANALYSIS_CRS <- "EPSG:32642"
CELL_KM2_FACTOR <- 1e-6
LC_LEVELS <- c("RG", "PG", "RL", "CL")

# --- density from best landcover3 ER GLMM + shared ESW -----------------------

landcover_densities <- function() {
  if (!file.exists(HABITAT_SEGMENT_CSV)) {
    stop("Missing ", HABITAT_SEGMENT_CSV, " — run 03_habitat_association.R first.")
  }
  if (!file.exists(DS_POOLED_ESW_CSV)) {
    stop("Missing ", DS_POOLED_ESW_CSV, " — run 02_density_yearwise.R first.")
  }

  dat <- read.csv(HABITAT_SEGMENT_CSV, stringsAsFactors = FALSE) %>%
    mutate(
      year = factor(year, levels = WINTER_SEASONS),
      landcover3 = factor(landcover3, levels = LC_LEVELS),
      n_wbb = as.numeric(n_wbb),
      effort_km = as.numeric(effort_km)
    ) %>%
    filter(!is.na(landcover3), is.finite(effort_km), effort_km > 0)

  message("Refitting landcover3 ER GLMM (n=", nrow(dat), ") …")
  ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
  fit <- suppressWarnings(glmer(
    n_wbb ~ landcover3 + (1 | year) + offset(log(effort_km)),
    family = poisson(link = "log"),
    data = dat,
    control = ctrl
  ))

  # Marginal mean ER at effort = 1 km, year RE = 0
  nd <- data.frame(
    landcover3 = factor(LC_LEVELS, levels = LC_LEVELS),
    year = factor(WINTER_SEASONS[1], levels = WINTER_SEASONS),
    effort_km = 1
  )
  pr <- predict(fit, newdata = nd, re.form = NA, se.fit = TRUE, type = "link")
  # ER per km = exp(eta) when offset uses effort_km = 1
  er <- exp(pr$fit)
  # delta method on log link: CV(ER) ≈ se(eta)
  cv_er <- as.numeric(pr$se.fit)
  er_lcl <- exp(pr$fit - 1.96 * pr$se.fit)
  er_ucl <- exp(pr$fit + 1.96 * pr$se.fit)

  esw <- read.csv(DS_POOLED_ESW_CSV, stringsAsFactors = FALSE)
  esw_km <- esw$overall_esw_km[1]
  cv_det <- esw$cv_det[1]
  cv_d <- sqrt(cv_er^2 + cv_det^2)
  d <- er / (2 * esw_km)
  # log-normal CI on D
  cfac <- exp(1.96 * sqrt(log(1 + cv_d^2)))

  out <- data.frame(
    landcover3 = LC_LEVELS,
    ER = as.numeric(er),
    ER_lcl = as.numeric(er_lcl),
    ER_ucl = as.numeric(er_ucl),
    cv_er = cv_er,
    esw_km = esw_km,
    cv_det = cv_det,
    cv_density = cv_d,
    density_per_km2 = as.numeric(d),
    density_lcl = as.numeric(d / cfac),
    density_ucl = as.numeric(d * cfac),
    detection_model = esw$detection_model[1],
    er_model = "landcover3",
    stringsAsFactors = FALSE
  )
  write.csv(out, file.path(OUTPUT_DIR, "08_landcover3_densities.csv"), row.names = FALSE)
  out
}

# --- habitat helpers ---------------------------------------------------------

tidyr_replace_na <- function(x) {
  x[is.na(x)] <- 0
  x
}

read_blocks <- function(path, label) {
  b <- st_read(path, quiet = TRUE)
  if (is.na(st_crs(b))) st_crs(b) <- ANALYSIS_CRS else b <- st_transform(b, ANALYSIS_CRS)
  b$block_set <- label
  b
}

as_presence01 <- function(r) {
  x <- terra::ifel(is.na(r), 0, r)
  terra::ifel(x == 1, 1L, 0L)
}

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

rasterize_poly01 <- function(path, template) {
  g <- st_read(path, quiet = TRUE)
  if (is.na(st_crs(g))) st_crs(g) <- 4326
  g <- st_transform(g, ANALYSIS_CRS)
  g <- st_make_valid(g)
  r <- terra::rasterize(terra::vect(g), template, field = 1, background = 0, touches = TRUE)
  terra::ifel(is.na(r), 0L, r)
}

build_habitat_lc3 <- function(blocks_sf) {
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

  message("  rasterizing protected / regenerating / kharif …")
  prot <- rasterize_poly01(PROTECTED_GRASS_GJ, template)
  regen <- rasterize_poly01(REGENERATING_AGRI_GJ, template)
  agri <- align_mask(KHARIF_AG_TIF, template)

  inside <- terra::rasterize(
    terra::vect(blocks_sf), template,
    field = 1, background = 0, touches = TRUE
  )
  inside <- terra::ifel(is.na(inside), 0L, inside)
  suitable <- terra::ifel(inside == 1 & unsuitable == 0, 1L, 0L)
  unsuit_inside <- terra::ifel(inside == 1 & unsuitable == 1, 1L, 0L)

  # Priority on suitable cells: PG > RG > CL > RL
  pg <- terra::ifel(suitable == 1 & prot == 1, 1L, 0L)
  rg <- terra::ifel(suitable == 1 & prot == 0 & regen == 1, 1L, 0L)
  cl <- terra::ifel(suitable == 1 & prot == 0 & regen == 0 & agri == 1, 1L, 0L)
  rl <- terra::ifel(suitable == 1 & prot == 0 & regen == 0 & agri == 0, 1L, 0L)

  list(
    template = template,
    cell_km2 = prod(terra::res(template)) * CELL_KM2_FACTOR,
    PG = pg, RG = rg, RL = rl, CL = cl,
    unsuitable = unsuit_inside,
    inside = inside
  )
}

area_by_block_lc3 <- function(blocks_sf, habitat) {
  ids <- as.character(blocks_sf$ID_6km)
  blocks_sf$.rid <- seq_len(nrow(blocks_sf))
  rid_r <- terra::rasterize(
    terra::vect(blocks_sf), habitat$template,
    field = ".rid", background = NA, touches = TRUE
  )

  pix <- data.frame(
    rid = as.integer(terra::values(rid_r)[, 1]),
    PG = as.integer(terra::values(habitat$PG)[, 1]),
    RG = as.integer(terra::values(habitat$RG)[, 1]),
    RL = as.integer(terra::values(habitat$RL)[, 1]),
    CL = as.integer(terra::values(habitat$CL)[, 1]),
    unsuitable = as.integer(terra::values(habitat$unsuitable)[, 1])
  )
  pix <- pix[!is.na(pix$rid), , drop = FALSE]

  by_rid <- pix %>%
    group_by(rid) %>%
    summarise(
      A_PG_km2 = sum(PG, na.rm = TRUE) * habitat$cell_km2,
      A_RG_km2 = sum(RG, na.rm = TRUE) * habitat$cell_km2,
      A_RL_km2 = sum(RL, na.rm = TRUE) * habitat$cell_km2,
      A_CL_km2 = sum(CL, na.rm = TRUE) * habitat$cell_km2,
      A_unsuitable_km2 = sum(unsuitable, na.rm = TRUE) * habitat$cell_km2,
      .groups = "drop"
    )

  out <- data.frame(ID_6km = ids, rid = blocks_sf$.rid, stringsAsFactors = FALSE) %>%
    left_join(by_rid, by = "rid") %>%
    mutate(
      across(starts_with("A_"), tidyr_replace_na),
      A_suitable_km2 = A_PG_km2 + A_RG_km2 + A_RL_km2 + A_CL_km2
    ) %>%
    select(ID_6km, A_PG_km2, A_RG_km2, A_RL_km2, A_CL_km2,
           A_suitable_km2, A_unsuitable_km2)

  total <- data.frame(
    ID_6km = "ALL",
    A_PG_km2 = sum(out$A_PG_km2),
    A_RG_km2 = sum(out$A_RG_km2),
    A_RL_km2 = sum(out$A_RL_km2),
    A_CL_km2 = sum(out$A_CL_km2),
    A_suitable_km2 = sum(out$A_suitable_km2),
    A_unsuitable_km2 = sum(out$A_unsuitable_km2),
    stringsAsFactors = FALSE
  )
  bind_rows(out, total)
}

project_n_lc3 <- function(area_all, dens) {
  rows <- lapply(LC_LEVELS, function(lc) {
    a <- area_all[[paste0("A_", lc, "_km2")]][1]
    d <- dens[dens$landcover3 == lc, , drop = FALSE]
    data.frame(
      landcover3 = lc,
      area_km2 = a,
      density_per_km2 = d$density_per_km2,
      N = a * d$density_per_km2,
      N_lcl = a * d$density_lcl,
      N_ucl = a * d$density_ucl,
      stringsAsFactors = FALSE
    )
  })
  tab <- bind_rows(rows)
  total <- data.frame(
    landcover3 = "Total",
    area_km2 = sum(tab$area_km2),
    density_per_km2 = NA_real_,
    N = sum(tab$N),
    N_lcl = sum(tab$N_lcl),
    N_ucl = sum(tab$N_ucl),
    stringsAsFactors = FALSE
  )
  bind_rows(tab, total)
}

map_500m_lc3 <- function(blocks_sf, habitat, dens, block_set) {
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
    PG = as.integer(terra::values(habitat$PG)[, 1]),
    RG = as.integer(terra::values(habitat$RG)[, 1]),
    RL = as.integer(terra::values(habitat$RL)[, 1]),
    CL = as.integer(terra::values(habitat$CL)[, 1]),
    unsuitable = as.integer(terra::values(habitat$unsuitable)[, 1])
  )
  pix <- pix[!is.na(pix$cid), , drop = FALSE]

  by_cid <- pix %>%
    group_by(cid) %>%
    summarise(
      A_PG_km2 = sum(PG, na.rm = TRUE) * habitat$cell_km2,
      A_RG_km2 = sum(RG, na.rm = TRUE) * habitat$cell_km2,
      A_RL_km2 = sum(RL, na.rm = TRUE) * habitat$cell_km2,
      A_CL_km2 = sum(CL, na.rm = TRUE) * habitat$cell_km2,
      A_unsuitable_km2 = sum(unsuitable, na.rm = TRUE) * habitat$cell_km2,
      .groups = "drop"
    )

  d <- setNames(dens$density_per_km2, dens$landcover3)
  att <- st_drop_geometry(grid) %>%
    mutate(cid = .cid) %>%
    left_join(by_cid, by = "cid") %>%
    mutate(
      across(c(A_PG_km2, A_RG_km2, A_RL_km2, A_CL_km2, A_unsuitable_km2),
             tidyr_replace_na),
      A_suitable_km2 = A_PG_km2 + A_RG_km2 + A_RL_km2 + A_CL_km2,
      N_hat = A_PG_km2 * d[["PG"]] + A_RG_km2 * d[["RG"]] +
        A_RL_km2 * d[["RL"]] + A_CL_km2 * d[["CL"]],
      block_set = block_set
    ) %>%
    select(-cid, -.cid)

  st_sf(att, geometry = st_geometry(grid))
}

run_block_set <- function(path, label, dens) {
  message("=== ", label, " ===")
  blocks <- read_blocks(path, label)
  message("  blocks: ", nrow(blocks))
  habitat <- build_habitat_lc3(blocks)
  area_tab <- area_by_block_lc3(blocks, habitat)
  area_tab$block_set <- label
  area_all <- area_tab[area_tab$ID_6km == "ALL", , drop = FALSE]
  n_tab <- project_n_lc3(area_all, dens)
  n_tab$block_set <- label
  map_sf <- map_500m_lc3(blocks, habitat, dens, label)
  list(area = area_tab, totals = n_tab, map = map_sf)
}

# --- main --------------------------------------------------------------------

dens <- landcover_densities()
message("Densities (birds/km²):")
print(dens[, c("landcover3", "ER", "density_per_km2", "density_lcl", "density_ucl")])

sampled <- run_block_set(SAMPLED_BLOCKS_GJ, "sampled", dens)
extrap <- run_block_set(EXTRAPOLATION_BLOCKS_GJ, "extrapolation", dens)

write.csv(
  sampled$area,
  file.path(OUTPUT_DIR, "08_population_projection_habitat_area_sampled.csv"),
  row.names = FALSE
)
write.csv(
  extrap$area,
  file.path(OUTPUT_DIR, "08_population_projection_habitat_area_extrapolation.csv"),
  row.names = FALSE
)
write.csv(
  sampled$totals,
  file.path(OUTPUT_DIR, "08_population_projection_totals_sampled.csv"),
  row.names = FALSE
)
write.csv(
  extrap$totals,
  file.path(OUTPUT_DIR, "08_population_projection_totals_extrapolation.csv"),
  row.names = FALSE
)

gpkg_s <- file.path(OUTPUT_DIR, "08_population_projection_500m_sampled.gpkg")
gpkg_e <- file.path(OUTPUT_DIR, "08_population_projection_500m_extrapolation.gpkg")
if (file.exists(gpkg_s)) unlink(gpkg_s)
if (file.exists(gpkg_e)) unlink(gpkg_e)
st_write(sampled$map, gpkg_s, quiet = TRUE)
st_write(extrap$map, gpkg_e, quiet = TRUE)
write.csv(st_drop_geometry(sampled$map),
          file.path(OUTPUT_DIR, "08_population_projection_500m_sampled.csv"),
          row.names = FALSE)
write.csv(st_drop_geometry(extrap$map),
          file.path(OUTPUT_DIR, "08_population_projection_500m_extrapolation.csv"),
          row.names = FALSE)

fmt_n <- function(m, l, u) sprintf("%.1f (%.1f–%.1f)", m, l, u)
fmt_d <- function(m, l, u) sprintf("%.3f (%.3f–%.3f)", m, l, u)

s_area <- sampled$area[sampled$area$ID_6km == "ALL", ]
e_area <- extrap$area[extrap$area$ID_6km == "ALL", ]
row_lc <- function(tab, lc) tab[tab$landcover3 == lc, , drop = FALSE]

lines <- c(
  "# Population projection — landcover3 (model ER × shared ESW)",
  "",
  "Encounter rates: marginal means from best habitat ER GLMM (`landcover3`), year RE = 0.",
  "Detection: pooled null half-normal ESW from `02`. Density D = ER / (2 · ESW).",
  "Suitable area after masks; priority PG > RG > CL > RL.",
  "",
  "## Densities (birds / km²)",
  ""
)
for (lc in LC_LEVELS) {
  d <- dens[dens$landcover3 == lc, ]
  lines <- c(lines, paste0(
    "- ", lc, ": ER=", sprintf("%.3f", d$ER),
    " → D=", fmt_d(d$density_per_km2, d$density_lcl, d$density_ucl)
  ))
}

add_block_section <- function(lines, title, area, totals, n_cells) {
  tot <- row_lc(totals, "Total")
  c(
    lines, "", paste0("## ", title), "",
    paste0("- PG: ", round(area$A_PG_km2, 2), " km² → N=",
           fmt_n(row_lc(totals, "PG")$N, row_lc(totals, "PG")$N_lcl, row_lc(totals, "PG")$N_ucl)),
    paste0("- RG: ", round(area$A_RG_km2, 2), " km² → N=",
           fmt_n(row_lc(totals, "RG")$N, row_lc(totals, "RG")$N_lcl, row_lc(totals, "RG")$N_ucl)),
    paste0("- RL (other grassland): ", round(area$A_RL_km2, 2), " km² → N=",
           fmt_n(row_lc(totals, "RL")$N, row_lc(totals, "RL")$N_lcl, row_lc(totals, "RL")$N_ucl)),
    paste0("- CL (agri): ", round(area$A_CL_km2, 2), " km² → N=",
           fmt_n(row_lc(totals, "CL")$N, row_lc(totals, "CL")$N_lcl, row_lc(totals, "CL")$N_ucl)),
    paste0("- Unsuitable: ", round(area$A_unsuitable_km2, 2), " km²"),
    paste0("- **N Total: ", fmt_n(tot$N, tot$N_lcl, tot$N_ucl), "**"),
    paste0("- 500 m cells: ", n_cells)
  )
}

lines <- add_block_section(lines, "Sampled blocks", s_area, sampled$totals, nrow(sampled$map))
lines <- add_block_section(lines, "Extrapolation blocks", e_area, extrap$totals, nrow(extrap$map))
lines <- c(
  lines, "", "## Outputs", "",
  "- `08_landcover3_densities.csv`",
  "- `08_population_projection_habitat_area_*.csv`",
  "- `08_population_projection_totals_*.csv`",
  "- `08_population_projection_500m_*.gpkg` / `.csv`"
)
writeLines(lines, file.path(OUTPUT_DIR, "08_population_projection_summary.md"))

message("08 landcover3 projection done.")
message(
  "Sampled N=", round(row_lc(sampled$totals, "Total")$N, 1),
  "; Extrapolation N=", round(row_lc(extrap$totals, "Total")$N, 1)
)
