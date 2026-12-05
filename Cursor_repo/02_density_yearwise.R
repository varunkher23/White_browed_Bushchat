# =============================================================================
# 02_density_yearwise.R — distance-sampling density + encounter rate
# =============================================================================
# 1) Compete half-normal DFs on pooled detections (null / year / stratum2 / both);
#    AIC + parsimony (Δ≤2 → simpler). Shared ESW used for all winters.
# 2) Per winter (+ pooled): design-based ER & D = n/(2 L ESW); ER GLM null vs
#    stratum2; pooled GLMM with year RE (+ OLRE if overdispersed); Moran's I.
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(Distance)
  library(lme4)
})

source("Cursor_repo/config.R")
ensure_dirs()

wbb_det <- readRDS(file.path(INTERMEDIATE_DIR, "wbb_detections.rds"))
er_table <- read.csv(file.path(INTERMEDIATE_DIR, "segment_ER.csv"), stringsAsFactors = FALSE)

ds_formulas <- list(
  null = ~ 1, year = ~ year, stratum2 = ~ stratum2, year_stratum2 = ~ year + stratum2
)
ds_complexity <- c(null = 0, year = 1, stratum2 = 1, year_stratum2 = 2)
er_complexity <- c(null = 0, stratum2 = 1)

prepare_ds_data <- function(det) {
  out <- det %>%
    ungroup() %>%
    filter(!is.na(distance), distance >= 0, distance <= DISTANCE_TRUNC_M) %>%
    as.data.frame()
  out$object <- seq_len(nrow(out))
  out$distance <- as.numeric(out$distance)
  out$size <- as.numeric(out$size)
  out$Effort <- as.numeric(out$Effort)
  out$year <- factor(as.character(out$Survey_Season), levels = WINTER_SEASONS)
  out$stratum2 <- factor(out$stratum2, levels = c("Grassland", "Agri"))
  keep <- intersect(
    c("distance", "object", "size", "Effort", "Sample.Label",
      "Region.Label", "Area", "year", "stratum2", "Survey_Season"),
    names(out)
  )
  out[, keep, drop = FALSE]
}

extract_aic <- function(fit) {
  tryCatch(as.numeric(summary(fit)$ds$aic), error = function(e) {
    tryCatch(AIC(fit)$AIC, error = function(e2) NA_real_)
  })
}

cvm_gof <- function(fit) {
  if (is.null(fit)) return(c(CvM_W = NA_real_, CvM_p = NA_real_))
  gof <- tryCatch(gof_ds(fit, plot = FALSE, ks = FALSE, chisq = FALSE),
                  error = function(e) NULL)
  if (is.null(gof) || is.null(gof$dsgof$CvM)) return(c(CvM_W = NA_real_, CvM_p = NA_real_))
  c(CvM_W = as.numeric(gof$dsgof$CvM$W), CvM_p = as.numeric(gof$dsgof$CvM$p))
}

overall_esw <- function(fit) {
  avg_p <- tryCatch(as.numeric(summary(fit)$ds$average.p), error = function(e) NA_real_)
  list(average_p = avg_p, esw_km = avg_p * DISTANCE_TRUNC_M / 1000)
}

predict_df <- function(fit, newdata) {
  nd <- as.data.frame(newdata)
  if (!"distance" %in% names(nd)) nd$distance <- 0
  pred_p <- tryCatch(predict(fit, newdata = nd, compute = TRUE, esw = FALSE),
                     error = function(e) NULL)
  pred_esw <- tryCatch(predict(fit, newdata = nd, compute = TRUE, esw = TRUE),
                       error = function(e) NULL)
  if (is.null(pred_p) || is.null(pred_esw)) return(NULL)
  list(average_p = as.numeric(pred_p$fitted), esw_km = as.numeric(pred_esw$fitted) / 1000)
}

# ESW per year; effort-weight stratum levels when the DF includes stratum2
esw_by_year <- function(fit, model_name, er_table) {
  ov <- overall_esw(fit)
  bind_rows(lapply(WINTER_SEASONS, function(yr) {
    er_y <- er_table %>% filter(Survey_Season == yr)
    if (nrow(er_y) == 0) return(NULL)
    p <- ov$average_p
    esw <- ov$esw_km
    if (model_name != "null") {
      st <- er_y %>%
        group_by(stratum2) %>%
        summarise(effort_km = sum(effort_km), .groups = "drop") %>%
        mutate(stratum2 = factor(as.character(stratum2), levels = c("Grassland", "Agri")))
      nd <- data.frame(
        year = factor(yr, levels = WINTER_SEASONS),
        stratum2 = st$stratum2
      )
      if (model_name == "year") nd <- data.frame(year = factor(yr, levels = WINTER_SEASONS))
      if (model_name == "stratum2") nd <- data.frame(stratum2 = st$stratum2)
      pr <- predict_df(fit, nd)
      if (!is.null(pr)) {
        if (nrow(nd) == 1L || sum(st$effort_km) <= 0) {
          p <- pr$average_p[1]; esw <- pr$esw_km[1]
        } else {
          w <- st$effort_km / sum(st$effort_km)
          p <- sum(pr$average_p * w); esw <- sum(pr$esw_km * w)
        }
      }
    }
    data.frame(season = yr, detection_model = model_name,
               average_p = as.numeric(p), esw_km = as.numeric(esw),
               stringsAsFactors = FALSE)
  }))
}

# ---- 1) Competing detection functions ---------------------------------------
message("Fitting competing detection functions...")
det_pooled <- prepare_ds_data(wbb_det)
n_wbb_pooled <- sum(det_pooled$size, na.rm = TRUE)

ds_fits <- list()
ds_rows <- list()
for (nm in names(ds_formulas)) {
  message("  ds: ", nm)
  fit <- tryCatch(
    ds(data = det_pooled, transect = "line", key = "hn",
       truncation = DISTANCE_TRUNC_M, formula = ds_formulas[[nm]], quiet = TRUE),
    error = function(e) { message("ds failed ", nm, ": ", conditionMessage(e)); NULL }
  )
  ds_fits[[nm]] <- fit
  gof <- cvm_gof(fit)
  ds_rows[[nm]] <- data.frame(
    model = nm,
    formula = paste(deparse(ds_formulas[[nm]]), collapse = ""),
    n_params = ds_complexity[[nm]] + 1L,
    n_wbb = n_wbb_pooled,
    converged = !is.null(fit),
    AIC = if (is.null(fit)) NA_real_ else extract_aic(fit),
    CvM_W = gof[["CvM_W"]], CvM_p = gof[["CvM_p"]],
    stringsAsFactors = FALSE
  )
}
ds_tab <- select_parsimony(bind_rows(ds_rows), "AIC", ds_complexity)
write.csv(ds_tab, file.path(OUTPUT_DIR, "02_ds_model_compare_pooled_detection.csv"),
          row.names = FALSE)
write.csv(ds_tab[, c("model", "CvM_W", "CvM_p")],
          file.path(OUTPUT_DIR, "02_ds_gof_cvm.csv"), row.names = FALSE)

best_ds <- ds_tab$model[ds_tab$selected][1]
if (is.na(best_ds) || !length(best_ds)) best_ds <- ds_tab$model[1]
if (is.na(best_ds)) stop("No detection function converged.")

best_fit <- ds_fits[[best_ds]]
ov <- overall_esw(best_fit)
esw_year <- esw_by_year(best_fit, best_ds, er_table)

p_sm <- tryCatch(summary(best_fit)$ds, error = function(e) NULL)
p_cv_det <- tryCatch(p_sm$average.p.se / p_sm$average.p, error = function(e) NA_real_)
if (!is.finite(p_cv_det)) p_cv_det <- 0

best_cvm <- ds_tab[ds_tab$model == best_ds, , drop = FALSE]
message("Selected DF: ", best_ds,
        " | average.p=", round(ov$average_p, 4),
        " | ESW(km)=", round(ov$esw_km, 4),
        " | CvM p=", round(best_cvm$CvM_p[1], 3))

write.csv(esw_year, file.path(OUTPUT_DIR, "02_ds_esw_by_year.csv"), row.names = FALSE)
write.csv(
  data.frame(
    detection_model = best_ds, n_wbb_pooled = n_wbb_pooled,
    truncation_m = DISTANCE_TRUNC_M,
    overall_average_p = ov$average_p, overall_esw_km = ov$esw_km,
    cv_det = p_cv_det, CvM_W = best_cvm$CvM_W[1], CvM_p = best_cvm$CvM_p[1],
    stringsAsFactors = FALSE
  ),
  file.path(OUTPUT_DIR, "02_ds_pooled_esw.csv"), row.names = FALSE
)
saveRDS(best_fit, file.path(INTERMEDIATE_DIR, "02_best_ds_pooled.rds"))

# ---- 2) ER + density --------------------------------------------------------

fit_er_season <- function(season_label, er) {
  message("ER: ", season_label)
  er$stratum2 <- factor(er$stratum2, levels = c("Grassland", "Agri"))
  formulas <- list(null = n_wbb ~ 1, stratum2 = n_wbb ~ stratum2)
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
  select_parsimony(bind_rows(rows), "AICc", er_complexity)
}

fit_er_glmm_pooled <- function(er) {
  message("ER GLMM (pooled, year RE)...")
  dat <- er %>%
    mutate(
      stratum2 = factor(stratum2, levels = c("Agri", "Grassland")),
      year = factor(Survey_Season, levels = WINTER_SEASONS),
      obs_id = factor(seq_len(n()))
    )
  n_wbb <- sum(dat$n_wbb)
  n_years <- nlevels(droplevels(dat$year))
  ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

  fit_one <- function(formula, label) {
    fit <- tryCatch(
      suppressWarnings(glmer(formula, family = poisson(link = "log"),
                             data = dat, control = ctrl)),
      error = function(e) { message("GLMM failed (", label, ")"); NULL }
    )
    if (is.null(fit)) {
      return(list(
        row = data.frame(
          model = label, n_wbb = n_wbb, n_rows = nrow(dat), n_years = n_years,
          converged = FALSE, AIC = NA_real_, AICc = NA_real_,
          pearson_phi = NA_real_, logLik = NA_real_, stringsAsFactors = FALSE
        ),
        fit = NULL
      ))
    }
    pear <- sum(residuals(fit, type = "pearson")^2)
    rdf <- df.residual(fit)
    list(
      row = data.frame(
        model = label, n_wbb = n_wbb, n_rows = nrow(dat), n_years = n_years,
        converged = TRUE, AIC = AIC(fit), AICc = aicc(fit),
        pearson_phi = if (!is.null(rdf) && rdf > 0) pear / rdf else NA_real_,
        logLik = as.numeric(logLik(fit)), stringsAsFactors = FALSE
      ),
      fit = fit
    )
  }

  candidates <- list(
    null = n_wbb ~ 1 + (1 | year) + offset(log(effort_km)),
    stratum2 = n_wbb ~ stratum2 + (1 | year) + offset(log(effort_km)),
    null_olre = n_wbb ~ 1 + (1 | year) + (1 | obs_id) + offset(log(effort_km)),
    stratum2_olre = n_wbb ~ stratum2 + (1 | year) + (1 | obs_id) + offset(log(effort_km))
  )
  fits <- list(); rows <- list()
  for (nm in names(candidates)) {
    res <- fit_one(candidates[[nm]], nm)
    fits[[nm]] <- res$fit
    rows[[nm]] <- res$row
  }
  tab <- bind_rows(rows)
  tab$delta_AICc <- tab$AICc - min(tab$AICc[tab$converged], na.rm = TRUE)
  tab$selected <- FALSE
  if (any(tab$converged, na.rm = TRUE)) {
    best <- tab %>% filter(converged) %>% arrange(AICc) %>% slice(1)
    tab$selected[tab$model == best$model] <- TRUE
  }

  coef_rows <- lapply(c("stratum2", "stratum2_olre"), function(nm) {
    fit <- fits[[nm]]
    if (is.null(fit)) return(NULL)
    sm <- summary(fit)$coefficients
    vc <- as.data.frame(VarCorr(fit))
    year_var <- vc$vcov[vc$grp == "year"][1]
    olre_var <- vc$vcov[vc$grp == "obs_id"][1]
    beta <- sm["stratum2Grassland", "Estimate"]
    se <- sm["stratum2Grassland", "Std. Error"]
    data.frame(
      model = nm, term = "stratum2Grassland",
      estimate = beta, se = se,
      z = sm["stratum2Grassland", "z value"],
      p_value = sm["stratum2Grassland", "Pr(>|z|)"],
      rate_ratio = exp(beta),
      rr_lcl = exp(beta - 1.96 * se), rr_ucl = exp(beta + 1.96 * se),
      year_var = if (length(year_var)) year_var else NA_real_,
      year_sd = if (length(year_var)) sqrt(year_var) else NA_real_,
      olre_var = if (length(olre_var) && !is.na(olre_var)) olre_var else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  list(table = tab, coefs = bind_rows(coef_rows), fits = fits, data = dat)
}

moran_er_stratum2 <- function(er, xy, season_label, k = 4) {
  er <- er %>%
    mutate(
      seg_id = as.character(Transect_Name_2),
      stratum2 = factor(stratum2, levels = c("Agri", "Grassland")),
      ER = n_wbb / effort_km
    )
  fit <- tryCatch(
    glm(n_wbb ~ stratum2, family = poisson(link = "log"),
        offset = log(effort_km), data = er),
    error = function(e) NULL
  )
  mi_raw <- moran_knn(er$ER, er$seg_id, xy, k = k, nperm = 999)
  mi_resid <- if (!is.null(fit)) {
    moran_knn(residuals(fit, type = "pearson"), er$seg_id, xy, k = k, nperm = 999)
  } else NULL
  bind_rows(
    if (!is.null(mi_raw)) cbind(season = season_label, what = "ER_raw", mi_raw),
    if (!is.null(mi_resid)) cbind(season = season_label, what = "ER_resid_stratum2", mi_resid)
  )
}

# Design-based ER/D CIs (Fewster R2 + delta-method CV(D)^2 = CV(ER)^2 + CV(P_a)^2)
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

year_density <- function(season_label, er, esw_km, average_p) {
  st <- er_density_stats(er$n_wbb, er$effort_km, esw_km, p_cv = p_cv_det)
  data.frame(
    season = season_label, detection_model = best_ds,
    average_p = average_p, esw_km = esw_km,
    n_wbb = sum(er$n_wbb, na.rm = TRUE),
    effort_km = sum(er$effort_km, na.rm = TRUE),
    ER = st$ER, ER_lcl = st$ER_lcl, ER_ucl = st$ER_ucl,
    cv_er = st$cv_er, cv_det = st$cv_det, cv_density = st$cv_density,
    density_per_km2 = st$D, density_lcl = st$D_lcl, density_ucl = st$D_ucl,
    stringsAsFactors = FALSE
  )
}

stratum_density <- function(season_label, er, esw_km) {
  er$stratum2 <- factor(er$stratum2, levels = c("Grassland", "Agri"))
  strata <- levels(er$stratum2)[levels(er$stratum2) %in% unique(as.character(er$stratum2))]
  bind_rows(lapply(strata, function(st) {
    sub <- er[as.character(er$stratum2) == st, , drop = FALSE]
    s <- er_density_stats(sub$n_wbb, sub$effort_km, esw_km, p_cv = p_cv_det)
    data.frame(
      season = season_label, stratum2 = st,
      n_wbb = sum(sub$n_wbb, na.rm = TRUE),
      effort_km = sum(sub$effort_km, na.rm = TRUE), esw_km = esw_km,
      ER = s$ER, ER_lcl = s$ER_lcl, ER_ucl = s$ER_ucl,
      cv_er = s$cv_er, cv_det = s$cv_det, cv_density = s$cv_density,
      density_per_km2 = s$D, density_lcl = s$D_lcl, density_ucl = s$D_ucl,
      stringsAsFactors = FALSE
    )
  }))
}

fmt_dens <- function(d, gvsa, er_res) {
  lines <- c(
    paste0("## ", d$season[1]),
    sprintf("- All: n=%d, effort=%.2f km, ER=%.4f /km, D=%.4f /km2",
            d$n_wbb[1], d$effort_km[1], d$ER[1], d$density_per_km2[1])
  )
  for (i in seq_len(nrow(gvsa))) {
    lines <- c(lines, sprintf(
      "- %s: n=%d, effort=%.2f km, ER=%.4f /km, D=%.4f /km2",
      gvsa$stratum2[i], gvsa$n_wbb[i], gvsa$effort_km[i],
      gvsa$ER[i], gvsa$density_per_km2[i]
    ))
  }
  c(lines, paste0("- Best ER model: **", er_res$model[er_res$selected][1], "**"), "")
}

summaries <- c(
  "# Density + encounter rate", "",
  paste0("- Selected DF: **", best_ds, "**; average.p=", round(ov$average_p, 4),
         "; ESW=", round(ov$esw_km, 4), " km; CV(P_a)=", round(p_cv_det, 4)),
  paste0("- CvM W=", round(best_cvm$CvM_W[1], 4),
         " (p=", round(best_cvm$CvM_p[1], 3), ")"),
  paste0("- Pooled WBB individuals (distances): ", n_wbb_pooled),
  "",
  "D = n / (2 L ESW); CI via Fewster R2 + delta method. ER GLM: null vs stratum2.",
  ""
)

all_er <- list(); all_dens <- list(); all_gvsa <- list()

for (s in WINTER_SEASONS) {
  er <- er_table %>% filter(Survey_Season == s)
  er_res <- fit_er_season(s, er)
  esw_s <- esw_year %>% filter(season == s)
  esw_km_s <- if (nrow(esw_s)) esw_s$esw_km[1] else ov$esw_km
  p_s <- if (nrow(esw_s)) esw_s$average_p[1] else ov$average_p
  dens <- year_density(s, er, esw_km_s, p_s)
  gvsa <- stratum_density(s, er, esw_km_s)
  all_er[[s]] <- er_res; all_dens[[s]] <- dens; all_gvsa[[s]] <- gvsa
  write.csv(er_res, file.path(OUTPUT_DIR, paste0("02_er_model_compare_", s, ".csv")),
            row.names = FALSE)
  write.csv(dens, file.path(OUTPUT_DIR, paste0("02_density_", s, ".csv")), row.names = FALSE)
  write.csv(gvsa, file.path(OUTPUT_DIR, paste0("02_density_grassland_agri_", s, ".csv")),
            row.names = FALSE)
  summaries <- c(summaries, fmt_dens(dens, gvsa, er_res))
}

er_p <- er_table %>%
  group_by(Transect_Name_2, analysis_site, stratum2, stratum_prot, landcover3) %>%
  summarise(n_wbb = sum(n_wbb), effort_km = sum(effort_km), .groups = "drop") %>%
  mutate(ER = n_wbb / effort_km, PA = as.integer(n_wbb > 0))
er_res_p <- fit_er_season("pooled", er_p)
dens_p <- year_density("pooled", er_p, ov$esw_km, ov$average_p)
gvsa_p <- stratum_density("pooled", er_p, ov$esw_km)
all_er$pooled <- er_res_p; all_dens$pooled <- dens_p; all_gvsa$pooled <- gvsa_p
write.csv(er_res_p, file.path(OUTPUT_DIR, "02_er_model_compare_pooled.csv"), row.names = FALSE)
write.csv(dens_p, file.path(OUTPUT_DIR, "02_density_pooled.csv"), row.names = FALSE)
write.csv(gvsa_p, file.path(OUTPUT_DIR, "02_density_grassland_agri_pooled.csv"),
          row.names = FALSE)
summaries <- c(summaries, fmt_dens(dens_p, gvsa_p, er_res_p))

er_glmm <- fit_er_glmm_pooled(er_table)
write.csv(er_glmm$table, file.path(OUTPUT_DIR, "02_er_glmm_model_compare.csv"),
          row.names = FALSE)
write.csv(er_glmm$coefs, file.path(OUTPUT_DIR, "02_er_glmm_coefs.csv"), row.names = FALSE)
best_glmm <- er_glmm$table$model[er_glmm$table$selected][1]
best_coef <- er_glmm$coefs[er_glmm$coefs$model == best_glmm, , drop = FALSE]
if (nrow(best_coef) == 0 && any(er_glmm$coefs$model == "stratum2")) {
  best_coef <- er_glmm$coefs[er_glmm$coefs$model == "stratum2", , drop = FALSE]
}
summaries <- c(
  summaries,
  "## Pooled ER GLMM (year RE)",
  paste0("- AICc-best: **", best_glmm, "**"),
  paste0("- Pearson φ̂ (stratum2): ",
         round(er_glmm$table$pearson_phi[er_glmm$table$model == "stratum2"][1], 3),
         "; +OLRE: ",
         round(er_glmm$table$pearson_phi[er_glmm$table$model == "stratum2_olre"][1], 3))
)
if (nrow(best_coef) > 0) {
  summaries <- c(summaries, sprintf(
    "- Grassland:Agri RR (%s) = %.3f (%.3f–%.3f); z=%.2f, p=%.4g; year SD=%.4f",
    best_coef$model[1], best_coef$rate_ratio[1], best_coef$rr_lcl[1], best_coef$rr_ucl[1],
    best_coef$z[1], best_coef$p_value[1], best_coef$year_sd[1]
  ))
}

message("Moran's I (ER ~ stratum2)...")
set.seed(42)
seg_xy <- read.csv(file.path(INTERMEDIATE_DIR, "segment_centroids.csv"),
                   stringsAsFactors = FALSE)
moran_rows <- lapply(WINTER_SEASONS, function(s) {
  er_s <- er_table %>% filter(Survey_Season == s)
  if (nrow(er_s) == 0) return(NULL)
  moran_er_stratum2(er_s, seg_xy, s)
})
moran_rows$pooled <- moran_er_stratum2(er_p, seg_xy, "pooled")
moran_tab <- bind_rows(moran_rows)
write.csv(moran_tab, file.path(OUTPUT_DIR, "02_er_moran.csv"), row.names = FALSE)

summaries <- c(summaries, "",
               "## Moran's I (k=4, segment centroids)", "")
for (s in unique(moran_tab$season)) {
  sub <- moran_tab[moran_tab$season == s, , drop = FALSE]
  summaries <- c(summaries, paste0("### ", s))
  for (i in seq_len(nrow(sub))) {
    summaries <- c(summaries, sprintf(
      "- %s: I=%.3f (E=%.3f), n=%d, MC p=%.3f",
      sub$what[i], sub$observed[i], sub$expected[i], sub$n[i], sub$p.value[i]
    ))
  }
  summaries <- c(summaries, "")
}

write.csv(bind_rows(all_er), file.path(OUTPUT_DIR, "02_er_model_compare_all.csv"),
          row.names = FALSE)
write.csv(bind_rows(all_dens), file.path(OUTPUT_DIR, "02_density_all_years.csv"),
          row.names = FALSE)
write.csv(bind_rows(all_gvsa), file.path(OUTPUT_DIR, "02_density_grassland_agri_all.csv"),
          row.names = FALSE)
writeLines(summaries, file.path(OUTPUT_DIR, "02_density_summary.md"))
message("Density done.")
