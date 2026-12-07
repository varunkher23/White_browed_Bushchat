# =============================================================================
# 08_density_grassland_subtypes.R — density by grassland subtype + Agri
# =============================================================================
# Assign Grassland segments spatially:
#   Old_growth      = centroid in protected_grassland.geojson
#   Regenerating    = centroid in regenerating_agri.geojson (else if both: Old_growth)
#   Other_grassland = remaining Grassland
# Agri segments stay Agri.
# Density uses the common (pooled null) detection ESW from 02, coupled with
# design-based ER by habitat4; ER GLM null vs habitat4 ranked by AICc/parsimony.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(sf)
})

source("Cursor_repo/config.R")
ensure_dirs()
sf_use_s2(FALSE)

esw_path <- file.path(OUTPUT_DIR, "02_ds_pooled_esw.csv")
if (!file.exists(esw_path)) {
  stop("Missing ", esw_path, " — run 02_density_yearwise.R first.")
}
esw_tab <- read.csv(esw_path, stringsAsFactors = FALSE)
esw_km <- esw_tab$overall_esw_km[1]
p_cv_det <- esw_tab$cv_det[1]
if (!is.finite(p_cv_det)) p_cv_det <- 0
det_model <- esw_tab$detection_model[1]
message("Common DF: ", det_model, " | ESW=", round(esw_km, 5),
        " km | CV(P_a)=", round(p_cv_det, 4))

er_table <- read.csv(file.path(INTERMEDIATE_DIR, "segment_ER.csv"),
                     stringsAsFactors = FALSE)
seg_xy <- read.csv(file.path(INTERMEDIATE_DIR, "segment_centroids.csv"),
                   stringsAsFactors = FALSE)

# --- spatial assignment ------------------------------------------------------

read_union <- function(path) {
  x <- st_read(path, quiet = TRUE)
  x <- st_make_valid(st_transform(x, 32642))
  st_union(x)
}

pg_u <- read_union(PROTECTED_GRASSLAND_GJ)
rg_u <- read_union(REGENERATING_AGRI_GJ)

pts <- st_transform(
  st_as_sf(seg_xy, coords = c("lon", "lat"), crs = 4326),
  32642
)
in_pg <- as.logical(lengths(st_intersects(pts, pg_u)) > 0)
in_rg <- as.logical(lengths(st_intersects(pts, rg_u)) > 0)
seg_class <- data.frame(
  Transect_Name_2 = pts$seg_id,
  in_protected = in_pg,
  in_regenerating = in_rg,
  stringsAsFactors = FALSE
)

assign_habitat4 <- function(stratum2, in_protected, in_regenerating) {
  out <- rep(NA_character_, length(stratum2))
  agri <- as.character(stratum2) == "Agri"
  grass <- as.character(stratum2) == "Grassland"
  out[agri] <- "Agri"
  out[grass & in_protected] <- "Old_growth"
  out[grass & !in_protected & in_regenerating] <- "Regenerating"
  out[grass & !in_protected & !in_regenerating] <- "Other_grassland"
  factor(out, levels = HABITAT4_LEVELS)
}

er_table <- er_table %>%
  left_join(seg_class, by = "Transect_Name_2") %>%
  mutate(
    in_protected = ifelse(is.na(in_protected), FALSE, as.logical(in_protected)),
    in_regenerating = ifelse(is.na(in_regenerating), FALSE, as.logical(in_regenerating)),
    habitat4 = assign_habitat4(stratum2, in_protected, in_regenerating)
  )

seg_lookup <- er_table %>%
  distinct(Transect_Name_2, analysis_site, stratum2, stratum_prot, landcover3,
           in_protected, in_regenerating, habitat4)
write.csv(seg_lookup,
          file.path(OUTPUT_DIR, "08_segment_habitat4_assignment.csv"),
          row.names = FALSE)

message("Segment assignment (unique segments):")
print(table(seg_lookup$habitat4, useNA = "ifany"))

# --- ER/density helpers (Fewster R2 + delta method; same as 02) --------------

er_density_stats <- function(n_vec, l_vec, esw_km, p_cv = 0) {
  n_vec <- as.numeric(n_vec); l_vec <- as.numeric(l_vec)
  L <- sum(l_vec, na.rm = TRUE); n <- sum(n_vec, na.rm = TRUE); k <- length(n_vec)
  if (!is.finite(p_cv)) p_cv <- 0
  esw_ok <- is.finite(esw_km) && esw_km > 0
  out <- list(ER = NA_real_, ER_lcl = NA_real_, ER_ucl = NA_real_,
              cv_er = NA_real_, cv_det = p_cv, cv_density = NA_real_,
              D = NA_real_, D_lcl = NA_real_, D_ucl = NA_real_, k = k)
  if (L <= 0) return(out)
  ER <- n / L
  out$ER <- ER
  out$D <- if (esw_ok) ER / (2 * esw_km) else NA_real_

  if (n > 0 && k > 1) {
    var_er <- (k / (k - 1)) * sum((n_vec - ER * l_vec)^2) / (L^2)
    cv_er <- if (ER > 0) sqrt(var_er) / ER else 0
    if (is.finite(cv_er) && cv_er > 0) {
      cfac <- exp(1.96 * sqrt(log(1 + cv_er^2)))
      out$ER_lcl <- ER / cfac; out$ER_ucl <- ER * cfac
    } else {
      out$ER_lcl <- ER; out$ER_ucl <- ER
    }
  } else {
    out$ER_lcl <- (if (n > 0) qgamma(0.025, n) else 0) / L
    out$ER_ucl <- qgamma(0.975, n + 1) / L
    cv_er <- if (n > 0) 1 / sqrt(n) else NA_real_
  }
  out$cv_er <- cv_er

  if (esw_ok) {
    if (n > 0 && is.finite(cv_er)) {
      cv_d <- sqrt(cv_er^2 + p_cv^2)
      out$cv_density <- cv_d
      dfac <- exp(1.96 * sqrt(log(1 + cv_d^2)))
      out$D_lcl <- out$D / dfac; out$D_ucl <- out$D * dfac
    } else {
      out$cv_density <- NA_real_
      out$D_lcl <- 0; out$D_ucl <- out$ER_ucl / (2 * esw_km)
    }
  }
  out
}

habitat_density <- function(season_label, er) {
  er$habitat4 <- factor(as.character(er$habitat4), levels = HABITAT4_LEVELS)
  strata <- HABITAT4_LEVELS[HABITAT4_LEVELS %in% unique(as.character(er$habitat4))]
  bind_rows(lapply(strata, function(st) {
    sub <- er[as.character(er$habitat4) == st, , drop = FALSE]
    s <- er_density_stats(sub$n_wbb, sub$effort_km, esw_km, p_cv = p_cv_det)
    data.frame(
      season = season_label, habitat4 = st,
      n_segments = nrow(sub),
      n_wbb = sum(sub$n_wbb, na.rm = TRUE),
      effort_km = sum(sub$effort_km, na.rm = TRUE),
      esw_km = esw_km, detection_model = det_model,
      ER = s$ER, ER_lcl = s$ER_lcl, ER_ucl = s$ER_ucl,
      cv_er = s$cv_er, cv_det = s$cv_det, cv_density = s$cv_density,
      density_per_km2 = s$D, density_lcl = s$D_lcl, density_ucl = s$D_ucl,
      stringsAsFactors = FALSE
    )
  }))
}

fit_er_habitat4 <- function(season_label, er) {
  er <- er %>%
    mutate(habitat4 = factor(as.character(habitat4), levels = HABITAT4_LEVELS))
  # Reference = Other_grassland so contrasts are interpretable among grasslands
  er$habitat4 <- relevel(er$habitat4, ref = "Other_grassland")
  formulas <- list(
    null = n_wbb ~ 1,
    habitat4 = n_wbb ~ habitat4
  )
  complexity <- c(null = 0, habitat4 = 1)
  n_wbb <- sum(er$n_wbb)
  rows <- lapply(names(formulas), function(nm) {
    fit <- tryCatch(
      glm(formulas[[nm]], family = poisson(link = "log"),
          offset = log(er$effort_km), data = er),
      error = function(e) NULL
    )
    data.frame(
      season = season_label, model = nm, n_wbb = n_wbb,
      converged = !is.null(fit),
      AIC = if (is.null(fit)) NA_real_ else AIC(fit),
      AICc = if (is.null(fit)) NA_real_ else aicc(fit),
      stringsAsFactors = FALSE
    )
  })
  select_parsimony(bind_rows(rows), "AICc", complexity)
}

# --- year-wise + pooled ------------------------------------------------------

all_er <- list()
all_dens <- list()
summaries <- c(
  "# Density by grassland subtype (+ Agri)",
  "",
  paste0("- Common detection model (from 02): **", det_model, "**"),
  paste0("- ESW = ", round(esw_km, 5), " km; CV(P_a) = ", round(p_cv_det, 4)),
  "",
  "Grassland segments classified by centroid intersection:",
  "- **Old_growth** ← `protected_grassland.geojson`",
  "- **Regenerating** ← `regenerating_agri.geojson` (if not Old_growth)",
  "- **Other_grassland** ← remaining Grassland",
  "- **Agri** unchanged",
  "",
  "D = ER / (2 · ESW) with design-based Fewster R2 CIs; ER GLM null vs habitat4.",
  ""
)

for (s in WINTER_SEASONS) {
  er <- er_table %>% filter(Survey_Season == s)
  er_res <- fit_er_habitat4(s, er)
  dens <- habitat_density(s, er)
  all_er[[s]] <- er_res
  all_dens[[s]] <- dens
  write.csv(er_res, file.path(OUTPUT_DIR, paste0("08_er_model_compare_", s, ".csv")),
            row.names = FALSE)
  write.csv(dens, file.path(OUTPUT_DIR, paste0("08_density_habitat4_", s, ".csv")),
            row.names = FALSE)
  best <- er_res$model[er_res$selected][1]
  summaries <- c(summaries, paste0("## ", s),
                 paste0("- Best ER model: **", best, "**"))
  for (i in seq_len(nrow(dens))) {
    summaries <- c(summaries, sprintf(
      "- %s: n=%d, effort=%.2f km, ER=%.4f /km, D=%.4f /km2 (%.2f–%.2f)",
      dens$habitat4[i], dens$n_wbb[i], dens$effort_km[i], dens$ER[i],
      dens$density_per_km2[i], dens$density_lcl[i], dens$density_ucl[i]
    ))
  }
  summaries <- c(summaries, "")
}

er_p <- er_table %>%
  group_by(Transect_Name_2, analysis_site, stratum2, habitat4,
           in_protected, in_regenerating) %>%
  summarise(n_wbb = sum(n_wbb), effort_km = sum(effort_km), .groups = "drop")
er_res_p <- fit_er_habitat4("pooled", er_p)
dens_p <- habitat_density("pooled", er_p)
all_er$pooled <- er_res_p
all_dens$pooled <- dens_p
write.csv(er_res_p, file.path(OUTPUT_DIR, "08_er_model_compare_pooled.csv"),
          row.names = FALSE)
write.csv(dens_p, file.path(OUTPUT_DIR, "08_density_habitat4_pooled.csv"),
          row.names = FALSE)

best_p <- er_res_p$model[er_res_p$selected][1]
summaries <- c(summaries, "## pooled",
               paste0("- Best ER model: **", best_p, "**"))
for (i in seq_len(nrow(dens_p))) {
  summaries <- c(summaries, sprintf(
    "- %s: n=%d, effort=%.2f km, ER=%.4f /km, D=%.4f /km2 (%.2f–%.2f)",
    dens_p$habitat4[i], dens_p$n_wbb[i], dens_p$effort_km[i], dens_p$ER[i],
    dens_p$density_per_km2[i], dens_p$density_lcl[i], dens_p$density_ucl[i]
  ))
}

write.csv(bind_rows(all_er),
          file.path(OUTPUT_DIR, "08_er_model_compare_all.csv"), row.names = FALSE)
write.csv(bind_rows(all_dens),
          file.path(OUTPUT_DIR, "08_density_habitat4_all.csv"), row.names = FALSE)
writeLines(summaries, file.path(OUTPUT_DIR, "08_density_habitat4_summary.md"))
message("08 grassland-subtype density done. Pooled best ER=", best_p)
