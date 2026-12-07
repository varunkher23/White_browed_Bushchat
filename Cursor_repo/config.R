# =============================================================================
# config.R — shared configuration for the White-browed Bushchat (WBB) analyses
# =============================================================================
# Single source of truth for: file paths, the study species/seasons, distance-
# sampling truncation, MCMC settings, and — most importantly — the manually
# curated site design (which grids are Grassland vs Agri, which are Protected/
# Restored, which to exclude, and how "mix" sites are assembled from segments).
#
# ALL classification edits should happen HERE so every downstream script
# (00–05) inherits a consistent design. Sourced at the top of each script.
# =============================================================================

# --- Resolve the project root regardless of how the script is launched -------
# When run via `Rscript` / `source()`, the running file's path is available on
# the call stack as `sys.frames()[[1]]$ofile`, so config lives next to it and
# the project root is its parent. That handle is absent in some interactive
# contexts (e.g. pasted into the console), hence the fallback below.
.cfg_dir <- tryCatch(
  dirname(normalizePath(sys.frames()[[1]]$ofile)),
  error = function(e) NULL
)
if (is.null(.cfg_dir) || !nzchar(.cfg_dir)) {
  # Fallback for interactive use: guess based on the current working directory,
  # whether we're sitting at the project root or inside Cursor_repo/.
  if (file.exists("Cursor_repo/config.R")) {
    .cfg_dir <- normalizePath("Cursor_repo")
  } else if (file.exists("config.R") && dir.exists("GIS_Layers")) {
    .cfg_dir <- normalizePath(".")
  } else {
    .cfg_dir <- normalizePath("Cursor_repo")
  }
}

# --- Directory layout --------------------------------------------------------
PROJECT_ROOT <- normalizePath(file.path(.cfg_dir, ".."))
CURSOR_DIR <- file.path(PROJECT_ROOT, "Cursor_repo")
INTERMEDIATE_DIR <- file.path(CURSOR_DIR, "intermediates") # cached .rds/.csv between steps
OUTPUT_DIR <- file.path(CURSOR_DIR, "outputs")             # tables, summaries, figures

# --- Raw data sources --------------------------------------------------------
BIRD_RDS <- file.path(PROJECT_ROOT, "BirdData_12.09.2025")
# Compact GIS lives under Cursor_repo/ (clipped/compressed for GitHub)
GIS_DIR <- file.path(CURSOR_DIR, "GIS_Layers")
GRID_SHP <- file.path(GIS_DIR, "small_bird_grids.gpkg")
HABITAT_DIR <- file.path(PROJECT_ROOT, "habitat_23-24")

MASK_DIR <- file.path(GIS_DIR, "masks")
MASK_TIFS <- c(
  irrigated_ag = file.path(MASK_DIR, "irrigated_ag.tif"),
  rocky = file.path(MASK_DIR, "rocky.tif"),
  settlement = file.path(MASK_DIR, "settlement.tif"),
  undulating = file.path(MASK_DIR, "undulating.tif"),
  water = file.path(MASK_DIR, "water.tif")
)
KHARIF_AG_TIF <- file.path(GIS_DIR, "strata", "kharif_ag.tif")
PROTECTED_GRASS_GJ <- file.path(GIS_DIR, "strata", "protected_grassland.geojson")
PROTECTED_GRASSLAND_GJ <- PROTECTED_GRASS_GJ  # alias used by 08_density_grassland_subtypes.R
REGENERATING_AGRI_GJ <- file.path(GIS_DIR, "strata", "regenerating_agri.geojson")
ENCLOSURES_GPKG <- file.path(GIS_DIR, "strata", "enclosures.gpkg")
DNP_GPKG <- file.path(GIS_DIR, "strata", "desert_national_park.gpkg")
SAMPLED_BLOCKS_GJ <- file.path(GIS_DIR, "Study_blocks", "sampled_blocks.geojson")
EXTRAPOLATION_BLOCKS_GJ <- file.path(GIS_DIR, "Study_blocks", "extrapolation_blocks.geojson")
JAISALMER_500M_SHP <- file.path(GIS_DIR, "jaisalmer_500m_clip.gpkg")
DENSITY_STRATUM_CSV <- file.path(OUTPUT_DIR, "02_density_grassland_agri_all.csv")
DS_POOLED_ESW_CSV <- file.path(OUTPUT_DIR, "02_ds_pooled_esw.csv")
HABITAT_SEGMENT_CSV <- file.path(INTERMEDIATE_DIR, "habitat_bird_segment.csv")
POP_ANALYSIS_RES_M <- 30

# --- Study definition --------------------------------------------------------
SPECIES <- "Saxicola macrorhynchus"   # White-browed Bushchat (WBB), the focal species
WINTER_SEASONS <- c(                  # the four surveyed winters (primary periods for tPGOcc)
  "Winter_2021-2022",
  "Winter_2022-2023",
  "Winter_2023-2024",
  "Winter_2024-2025"
)

DISTANCE_TRUNC_M <- 100  # right-truncation for distance sampling (m); drops the sparse >100 m tail (~3% of detections)

# --- Legacy MCMC knobs (unused: occupancy is unmarked::occu / colext) --------
N_SAMPLES <- 5000
N_BURN <- 2000
N_THIN <- 2
N_CHAINS <- 3

# =============================================================================
# Site design (all IDs are PARENT grid IDs, e.g. "JSM34_31", i.e. the part of a
# segment name "JSM34_31_2" before the trailing segment number).
# =============================================================================
# Primary stratification: each analysis site is either Grassland or Agri.
GRASSLAND <- c(
  "JSM34_32", "JSM34_31", "JSM34_56", "JSM34_60",
  "JSM331_132", "JSM331_107", "JSM331_119", "JSM331_117",
  "JSM331_105", "JSM331_129", "JSM47_2", "JSM47_39",
  "JSM34_15", "JSM34_40", "JSM34_51",
  "JSM331_106", "JSM34_57", "JSM34_68"
)

AGRI <- c(
  "JSM34_67", "JSM34_71", "JSM34_42", "JSM34_25",
  "JSM34_106", "JSM34_118",
  "JSM331_93", "JSM331_104", "JSM331_103",
  "JSM47_17", "JSM47_5"
)

# Finer grassland sub-strata (used for the stratum_prot covariate):
PROTECTED <- c("JSM34_15", "JSM34_40", "JSM331_129")  # inside protected enclosures
RESTORED <- c("JSM331_106", "JSM34_57", "JSM34_68")   # actively restored grassland ("RG" landcover)

# Manual data-cleaning overrides:
EXCLUDE_PARENTS <- c("JSM34_59")          # whole grid dropped (not part of the design)
EXCLUDE_STANDALONE <- c("JSM331_118")     # parent dropped EXCEPT the segments listed in ALLOWED_118_SEGS
LANDCOVER_OVERRIDE <- c(JSM34_51 = "RL", JSM47_5 = "CL")  # force landcover3 for a grid whose shapefile value is wrong/ambiguous

# "Mix" sites: a handful of analysis sites are NOT a single grid but a bundle of
# individual segments drawn from several neighbouring grids (edge/mosaic areas).
# Each Mix<N> is treated as one analysis site built from these member segments.
MIX_SEGMENTS <- list(
  Mix1 = c("JSM34_57_4", "JSM34_68_1", "JSM34_56_3"),
  Mix2 = c("JSM331_106_4", "JSM331_105_3", "JSM331_118_2", "JSM331_117_1"),
  Mix3 = c("JSM331_117_3", "JSM331_117_4", "JSM331_129_2", "JSM331_129_3"),
  Mix4 = c("JSM331_118_3", "JSM331_119_2", "JSM331_107_4"),
  # Agri mosaic: the two surveyed JSM331_93 segments bundled with two JSM331_104
  # segments. Together with Mix6 this consumes all of JSM331_104's segments, so
  # JSM331_93 and JSM331_104 both drop out as standalone sites.
  Mix5 = c("JSM331_93_2", "JSM331_93_4", "JSM331_104_1", "JSM331_104_3"),
  # Second Agri mosaic: the remaining two JSM331_104 segments bundled with the
  # two surveyed JSM331_103 segments. This removes JSM331_103 as a standalone site.
  Mix6 = c("JSM331_104_2", "JSM331_104_4", "JSM331_103_1", "JSM331_103_3")
)

# Covariates for the Mix sites (they don't inherit a parent grid's covariates,
# so they are specified explicitly). Mix1-4 are grassland (Mix3 protected);
# Mix5 and Mix6 are the agricultural mosaics.
MIX_COVARS <- data.frame(
  analysis_site = c("Mix1", "Mix2", "Mix3", "Mix4", "Mix5", "Mix6"),
  stratum2 = c("Grassland", "Grassland", "Grassland", "Grassland", "Agri", "Agri"),
  stratum_prot = c("OG", "OG", "PG", "OG", "AG", "AG"),
  landcover3 = c("RG", "RG", "PG", "RG", "CL", "CL"),
  stringsAsFactors = FALSE
)

# Exception to EXCLUDE_STANDALONE: only these two JSM331_118 segments are kept
# (they feed the Mix sites); the rest of that parent grid is dropped.
ALLOWED_118_SEGS <- c("JSM331_118_2", "JSM331_118_3")

# Additional grids included in year-wise occupancy/density for the listed
# seasons and also in pooled occupancy/density. They remain outside the
# multi-season persistence analysis and the primary stratified design used to
# define "adaptive" segments in habitat association. All four are Agri.
YEARWISE_ONLY_SITES <- list(
  "Winter_2023-2024" = c("JSM47_8", "JSM47_20", "JSM47_22", "JSM47_33")
)

YEARWISE_ONLY_COVARS <- data.frame(
  analysis_site = unname(unlist(YEARWISE_ONLY_SITES, use.names = FALSE)),
  stratum2 = "Agri",
  stratum_prot = "AG",
  landcover3 = "CL",
  stringsAsFactors = FALSE
)

# --- Helper functions --------------------------------------------------------

# Invert MIX_SEGMENTS into a named lookup: segment_id -> Mix<N>.
segment_to_mix <- function() {
  out <- character()
  for (nm in names(MIX_SEGMENTS)) {
    out[MIX_SEGMENTS[[nm]]] <- nm
  }
  out
}

# Strip the trailing segment number to get the parent grid ID.
# "JSM34_31_2" -> "JSM34_31"  (returns NA if there's no separator to strip).
parent_from_segment <- function(seg) {
  parts <- strsplit(as.character(seg), "_", fixed = TRUE)
  vapply(parts, function(p) {
    if (length(p) < 2) return(NA_character_)
    paste(p[seq_len(length(p) - 1L)], collapse = "_")
  }, character(1))
}

# Map a raw segment name (Transect_Name_2) to its analysis site: a Mix site if
# the segment is a Mix member, otherwise the parent grid ID.
assign_analysis_site <- function(transect_name_2) {
  mix_map <- segment_to_mix()
  seg <- as.character(transect_name_2)
  site <- unname(mix_map[seg])
  parent <- parent_from_segment(seg)
  ifelse(!is.na(site), site, parent)
}

# TRUE if a segment belongs to the primary stratified design. This deliberately
# excludes YEARWISE_ONLY_SITES so habitat association can still treat those
# grids as adaptive-cluster segments outside the original sampling frame.
keep_primary_segment <- function(transect_name_2) {
  seg <- as.character(transect_name_2)
  parent <- parent_from_segment(seg)
  if (is.na(parent) || parent %in% EXCLUDE_PARENTS) return(FALSE)
  if (parent == "JSM331_118") return(seg %in% ALLOWED_118_SEGS)
  mix_map <- segment_to_mix()
  if (!is.na(unname(mix_map[seg]))) return(TRUE)
  parent %in% c(GRASSLAND, AGRI)
}

# TRUE for a site that is supplemental to one or more year-wise analyses.
is_yearwise_only_site <- function(analysis_site) {
  as.character(analysis_site) %in% unname(unlist(YEARWISE_ONLY_SITES, use.names = FALSE))
}

# TRUE if a segment belongs either to the primary design or to the supplemental
# site list for its survey season. Supplying the season is required for the
# supplemental rule; without it this behaves exactly like keep_primary_segment().
keep_segment <- function(transect_name_2, survey_season = NULL) {
  if (keep_primary_segment(transect_name_2)) return(TRUE)
  if (is.null(survey_season) || is.na(survey_season)) return(FALSE)
  parent <- parent_from_segment(transect_name_2)
  season_sites <- YEARWISE_ONLY_SITES[[as.character(survey_season)]]
  !is.null(season_sites) && !is.na(parent) && parent %in% season_sites
}

# Assemble the site-level covariate table (stratum2 / stratum_prot / landcover3)
# for every design site. Mix sites come from MIX_COVARS; standalone grids get
# stratum2 from GRASSLAND/AGRI, protection status from PROTECTED, and landcover
# from RESTORED > LANDCOVER_OVERRIDE > the grid shapefile lookup (in that order).
build_site_covariates <- function(grid_lc_lookup) {
  standalone_candidates <- setdiff(
    c(GRASSLAND, AGRI),
    c(EXCLUDE_PARENTS, EXCLUDE_STANDALONE)
  )
  rows <- lapply(standalone_candidates, function(p) {
    s2 <- if (p %in% GRASSLAND) "Grassland" else "Agri"
    # stratum_prot is grazing status: PG = protected/ungrazed, OG = grazed
    # (other) grassland, AG = agriculture.
    if (p %in% PROTECTED) {
      sp <- "PG"
    } else if (s2 == "Agri") {
      sp <- "AG"
    } else {
      sp <- "OG"
    }
    if (p %in% PROTECTED) {
      # Protected grassland gets its own landcover code (was RG).
      lc <- "PG"
    } else if (p %in% RESTORED) {
      lc <- "RG"
    } else if (p %in% names(LANDCOVER_OVERRIDE)) {
      lc <- unname(LANDCOVER_OVERRIDE[[p]])
    } else if (!is.null(grid_lc_lookup) && p %in% names(grid_lc_lookup)) {
      lc <- unname(grid_lc_lookup[[p]])
    } else {
      lc <- NA_character_
    }
    data.frame(
      analysis_site = p,
      stratum2 = s2,
      stratum_prot = sp,
      landcover3 = lc,
      stringsAsFactors = FALSE
    )
  })
  rbind(MIX_COVARS, YEARWISE_ONLY_COVARS, do.call(rbind, rows))
}

# Create the intermediates/ and outputs/ folders if they don't exist yet.
ensure_dirs <- function() {
  dir.create(INTERMEDIATE_DIR, showWarnings = FALSE, recursive = TRUE)
  dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)
}

# --- Shared stats helpers (02 / 03 / 03b) -------------------------------------

# AICc for glm or lme4::glmer. Optional k override.
aicc <- function(fit, k = NULL) {
  if (is.null(k)) {
    k <- if (inherits(fit, "merMod")) {
      length(fit@beta) + length(lme4::getME(fit, "theta"))
    } else {
      length(coef(fit))
    }
  }
  n <- nobs(fit)
  AIC(fit) + (2 * k * (k + 1)) / max(n - k - 1, 1)
}

# Mark selected model: lowest metric, but within delta prefer fewer terms.
# tab needs columns: model, converged, and `metric_col`. Drops non-converged.
select_parsimony <- function(tab, metric_col, complexity, delta = 2) {
  keep <- !is.na(tab[[metric_col]]) & !is.na(tab$converged) & tab$converged
  tab <- tab[keep, , drop = FALSE]
  dname <- paste0("delta_", metric_col)
  if (nrow(tab) == 0) {
    tab[[dname]] <- numeric(0)
    tab$selected <- logical(0)
    return(tab)
  }
  tab <- tab[order(tab[[metric_col]]), , drop = FALSE]
  tab[[dname]] <- tab[[metric_col]] - min(tab[[metric_col]])
  cand <- tab[tab[[dname]] <= delta, , drop = FALSE]
  cand$.c <- unname(complexity[cand$model])
  best <- cand[order(cand$.c, cand[[metric_col]]), , drop = FALSE][1, ]
  tab$selected <- tab$model == best$model
  tab
}

# Moran's I with k-NN binary weights. nperm > 0 → Monte Carlo two-sided p.
moran_knn <- function(values, seg_ids, xy, k = 4, nperm = 0) {
  xy2 <- xy[match(seg_ids, xy$seg_id), ]
  ok <- !is.na(xy2$lon) & !is.na(values) & is.finite(values)
  if (sum(ok) < (k + 2)) return(NULL)
  values <- values[ok]
  coords <- as.matrix(xy2[ok, c("lon", "lat")])
  n <- nrow(coords)
  d <- as.matrix(dist(coords))
  diag(d) <- Inf
  kk <- min(k, n - 1L)
  w <- matrix(0, n, n)
  for (i in seq_len(n)) w[i, order(d[i, ])[seq_len(kk)]] <- 1
  w <- (w + t(w)) > 0
  storage.mode(w) <- "numeric"
  z <- values - mean(values)
  den <- sum(z^2)
  Iexp <- -1 / (n - 1)
  if (den == 0) {
    return(data.frame(observed = 0, expected = Iexp, n = n, p.value = NA_real_))
  }
  s0 <- sum(w)
  Iobs <- (n / s0) * as.numeric(t(z) %*% w %*% z) / den
  p.value <- NA_real_
  if (nperm > 0) {
    Iperm <- replicate(nperm, {
      zp <- sample(z)
      (n / s0) * as.numeric(t(zp) %*% w %*% zp) / den
    })
    p.value <- (sum(abs(Iperm - Iexp) >= abs(Iobs - Iexp)) + 1) / (nperm + 1)
  }
  data.frame(observed = Iobs, expected = Iexp, n = n, p.value = p.value)
}
