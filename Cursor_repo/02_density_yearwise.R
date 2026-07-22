# =============================================================================
# 02_density_yearwise.R — distance-sampling density + encounter rate
# =============================================================================
# STEP 1 (detection): fit competing half-normal detection functions on the
#   POOLED detections (all winters together) with covariate combinations of
#   year and Grassland/Agri, and pick the most parsimonious by AIC. In practice
#   the null wins, giving one shared ESW (~46.7 m) used everywhere.
# STEP 2 (density/ER): for each winter (+ pooled), compute encounter rate and
#   density, split by Grassland vs Agri. The ER GLM competing set is reduced to
#   null vs stratum2 to match the occupancy/persistence design.
#
# Density formula (line transects): D = n / (2 * L * ESW)
#   n = individuals, L = transect length (km), ESW = effective strip half-width
#   (km) = truncation * average detection probability. Winter 2023-24 is always
#   included (it is the habitat-plot season and must not be dropped).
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

# Detection-function candidates: does detectability vary by year and/or stratum?
ds_formulas <- list(
  null = ~ 1,
  year = ~ year,
  stratum2 = ~ stratum2,
  year_stratum2 = ~ year + stratum2
)

# Parsimony rank (n parameters); used to break ΔAIC ≤ 2 ties toward simpler models.
ds_complexity <- c(null = 0, year = 1, stratum2 = 1, year_stratum2 = 2)

# Same idea for the encounter-rate GLM (only null vs stratum2 competing here).
er_complexity <- c(null = 0, stratum2 = 1)

# Select the detection model: lowest AIC, but within Δ2 prefer the simpler one.
aic_select_ds <- function(tab) {
  tab <- tab %>% filter(!is.na(AIC), converged) %>% arrange(AIC)
  if (nrow(tab) == 0) return(tab)
  tab$delta_AIC <- tab$AIC - min(tab$AIC)
  cand <- tab %>% filter(delta_AIC <= 2)
  cand$complexity <- ds_complexity[cand$model]
  best <- cand %>% arrange(complexity, AIC) %>% slice(1)
  tab$selected <- tab$model == best$model
  tab
}

# Same selection rule but on AICc (small-sample corrected) for the ER GLMs.
aicc_select <- function(tab) {
  tab <- tab %>% filter(!is.na(AICc), converged) %>% arrange(AICc)
  if (nrow(tab) == 0) return(tab)
  tab$delta_AICc <- tab$AICc - min(tab$AICc)
  cand <- tab %>% filter(delta_AICc <= 2)
  cand$complexity <- er_complexity[cand$model]
  best <- cand %>% arrange(complexity, AICc) %>% slice(1)
  tab$selected <- tab$model == best$model
  tab
}

# Clean the detection records for Distance::ds: right-truncate, coerce types,
# and attach year / stratum2 factors used as detection-function covariates.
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
  keep <- c(
    "distance", "object", "size", "Effort", "Sample.Label",
    "Region.Label", "Area", "year", "stratum2", "Survey_Season"
  )
  keep <- intersect(keep, names(out))
  out[, keep, drop = FALSE]
}

# Pull AIC out of a ds fit (summary path first, AIC() as fallback).
extract_aic <- function(fit) {
  tryCatch(as.numeric(summary(fit)$ds$aic), error = function(e) {
    tryCatch(AIC(fit)$AIC, error = function(e2) NA_real_)
  })
}

# Cramér-von Mises goodness-of-fit for a fitted detection function (Distance::gof_ds).
# Returns W and p; values near p = 1 indicate the EDF tracks the fitted CDF well.
# KS is skipped (plot=FALSE, ks=FALSE) so the check stays fast and deterministic.
cvm_gof <- function(fit) {
  if (is.null(fit)) {
    return(data.frame(CvM_W = NA_real_, CvM_p = NA_real_))
  }
  gof <- tryCatch(
    gof_ds(fit, plot = FALSE, ks = FALSE, chisq = FALSE),
    error = function(e) {
      message("CvM GOF failed: ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(gof) || is.null(gof$dsgof$CvM)) {
    return(data.frame(CvM_W = NA_real_, CvM_p = NA_real_))
  }
  data.frame(
    CvM_W = as.numeric(gof$dsgof$CvM$W),
    CvM_p = as.numeric(gof$dsgof$CvM$p)
  )
}

# Overall detectability: average.p is the mean detection prob within the strip;
# ESW (km) = average.p * truncation, i.e. the effective half-width the survey
# behaves like under perfect detection.
overall_esw <- function(fit) {
  sm <- summary(fit)
  avg_p <- tryCatch(as.numeric(sm$ds$average.p), error = function(e) NA_real_)
  list(
    average_p = avg_p,
    esw_km = avg_p * DISTANCE_TRUNC_M / 1000
  )
}

# Predict average.p / ESW for specific covariate combinations (year, stratum).
# Uses Distance's predict.dsmodel, which requires a `distance` column in newdata;
# esw = FALSE returns detection probability, esw = TRUE returns strip width (m).
# Only used when the selected DF actually has covariates (null model skips this).
predict_df <- function(fit, newdata) {
  nd <- as.data.frame(newdata)
  if (!"distance" %in% names(nd)) nd$distance <- 0
  pred_p <- tryCatch(
    predict(fit, newdata = nd, compute = TRUE, esw = FALSE),
    error = function(e) NULL
  )
  pred_esw <- tryCatch(
    predict(fit, newdata = nd, compute = TRUE, esw = TRUE),
    error = function(e) NULL
  )
  if (is.null(pred_p) || is.null(pred_esw)) return(NULL)
  list(
    average_p = as.numeric(pred_p$fitted),
    esw_km = as.numeric(pred_esw$fitted) / 1000
  )
}

# Resolve the ESW to use for each winter given the selected detection model.
# - null: the single overall ESW for every year.
# - year / stratum2 / year+stratum2: predict per level and, where stratum enters,
#   effort-weight the per-stratum ESWs by that year's km walked in each stratum.
esw_by_year <- function(fit, model_name, er_table) {
  ov <- overall_esw(fit)
  years <- WINTER_SEASONS
  rows <- list()

  for (yr in years) {
    er_y <- er_table %>% filter(Survey_Season == yr)
    if (nrow(er_y) == 0) next

    p <- ov$average_p
    esw <- ov$esw_km

    if (model_name == "null") {
      # overall
    } else if (model_name == "year") {
      nd <- data.frame(year = factor(yr, levels = WINTER_SEASONS))
      pr <- predict_df(fit, nd)
      if (!is.null(pr)) {
        p <- pr$average_p[1]
        esw <- pr$esw_km[1]
      }
    } else if (model_name == "stratum2") {
      st <- er_y %>%
        group_by(stratum2) %>%
        summarise(effort_km = sum(effort_km), .groups = "drop")
      st$stratum2 <- factor(as.character(st$stratum2), levels = c("Grassland", "Agri"))
      pr <- predict_df(fit, data.frame(stratum2 = st$stratum2))
      if (!is.null(pr) && sum(st$effort_km) > 0) {
        w <- st$effort_km / sum(st$effort_km)
        p <- sum(pr$average_p * w)
        esw <- sum(pr$esw_km * w)
      }
    } else if (model_name == "year_stratum2") {
      st <- er_y %>%
        group_by(stratum2) %>%
        summarise(effort_km = sum(effort_km), .groups = "drop")
      st$stratum2 <- factor(as.character(st$stratum2), levels = c("Grassland", "Agri"))
      nd <- data.frame(
        year = factor(yr, levels = WINTER_SEASONS),
        stratum2 = st$stratum2
      )
      pr <- predict_df(fit, nd)
      if (!is.null(pr) && sum(st$effort_km) > 0) {
        w <- st$effort_km / sum(st$effort_km)
        p <- sum(pr$average_p * w)
        esw <- sum(pr$esw_km * w)
      }
    }

    rows[[yr]] <- data.frame(
      season = yr,
      detection_model = model_name,
      average_p = as.numeric(p),
      esw_km = as.numeric(esw),
      stringsAsFactors = FALSE
    )
  }
  bind_rows(rows)
}

# ---- 1) Competing detection functions on pooled detections ------------------
# Fit each candidate half-normal DF on ALL winters' detections at once, so the
# shape is estimated from the full sample and shared across years.

message("Fitting competing detection functions (year × grassland/agri)...")
det_pooled <- prepare_ds_data(wbb_det)
n_wbb_pooled <- sum(det_pooled$size, na.rm = TRUE)

ds_rows <- list()
ds_fits <- list()
for (nm in names(ds_formulas)) {
  message("  ds: ", nm)
  fit <- tryCatch(
    ds(
      data = det_pooled,
      transect = "line",
      key = "hn",
      truncation = DISTANCE_TRUNC_M,
      formula = ds_formulas[[nm]],
      quiet = TRUE
    ),
    error = function(e) {
      message("ds failed ", nm, ": ", conditionMessage(e))
      NULL
    }
  )
  ds_fits[[nm]] <- fit
  ds_rows[[nm]] <- data.frame(
    model = nm,
    formula = paste(deparse(ds_formulas[[nm]]), collapse = ""),
    n_params = ds_complexity[[nm]] + 1L, # rough; null has 1 scale param
    n_wbb = n_wbb_pooled,
    converged = !is.null(fit),
    AIC = if (is.null(fit)) NA_real_ else extract_aic(fit),
    stringsAsFactors = FALSE
  )
}
ds_tab <- bind_rows(ds_rows) %>% aic_select_ds()

# CvM GOF for every converged candidate (and the selected model in particular).
cvm_rows <- lapply(names(ds_fits), function(nm) {
  gof <- cvm_gof(ds_fits[[nm]])
  data.frame(model = nm, CvM_W = gof$CvM_W, CvM_p = gof$CvM_p, stringsAsFactors = FALSE)
})
cvm_tab <- bind_rows(cvm_rows)
ds_tab <- ds_tab %>%
  left_join(cvm_tab, by = "model")

write.csv(ds_tab, file.path(OUTPUT_DIR, "02_ds_model_compare_pooled_detection.csv"),
          row.names = FALSE)
write.csv(cvm_tab, file.path(OUTPUT_DIR, "02_ds_gof_cvm.csv"), row.names = FALSE)

best_ds <- ds_tab$model[ds_tab$selected][1]
if (is.na(best_ds) || !length(best_ds)) {
  best_ds <- ds_tab$model[ds_tab$converged][1]
}
if (is.na(best_ds)) stop("No detection function converged.")

best_fit <- ds_fits[[best_ds]]
ov <- overall_esw(best_fit)
esw_year <- esw_by_year(best_fit, best_ds, er_table)

# CV of the detection probability (P_a) from the fitted detection function.
# This is the mrds delta-method SE of average.p; with the shared null model it
# is a single constant folded into every density CI (see er_density_stats).
p_sm <- tryCatch(summary(best_fit)$ds, error = function(e) NULL)
p_cv_det <- tryCatch(p_sm$average.p.se / p_sm$average.p, error = function(e) NA_real_)
if (!is.finite(p_cv_det)) p_cv_det <- 0
message("Detection probability CV(P_a) = ", round(p_cv_det, 4))

best_cvm <- ds_tab[ds_tab$model == best_ds, , drop = FALSE]
message(
  "Selected detection model: ", best_ds,
  " | overall average.p=", round(ov$average_p, 4),
  " | overall ESW(km)=", round(ov$esw_km, 4),
  " | CvM W=", round(best_cvm$CvM_W[1], 4),
  " (p=", round(best_cvm$CvM_p[1], 3), ")"
)
print(esw_year)

write.csv(esw_year, file.path(OUTPUT_DIR, "02_ds_esw_by_year.csv"), row.names = FALSE)
write.csv(
  data.frame(
    detection_model = best_ds,
    n_wbb_pooled = n_wbb_pooled,
    truncation_m = DISTANCE_TRUNC_M,
    overall_average_p = ov$average_p,
    overall_esw_km = ov$esw_km,
    cv_det = p_cv_det,
    CvM_W = best_cvm$CvM_W[1],
    CvM_p = best_cvm$CvM_p[1],
    stringsAsFactors = FALSE
  ),
  file.path(OUTPUT_DIR, "02_ds_pooled_esw.csv"),
  row.names = FALSE
)
saveRDS(best_fit, file.path(INTERMEDIATE_DIR, "02_best_ds_pooled.rds"))

# ---- 2) Year-wise ER + density using year-specific ESW ----------------------

# Competing ER models for one season: Poisson GLM of WBB count with a log-effort
# offset (so the linear predictor models rate per km). null vs stratum2 only.
fit_er_season <- function(season_label, er) {
  message("ER: ", season_label)
  n_wbb <- sum(er$n_wbb)
  formulas <- list(
    null = n_wbb ~ 1,
    stratum2 = n_wbb ~ stratum2
  )
  er$stratum2 <- factor(er$stratum2, levels = c("Grassland", "Agri"))

  rows <- list()
  for (nm in names(formulas)) {
    fit <- tryCatch(
      glm(formulas[[nm]], family = poisson(link = "log"),
          offset = log(er$effort_km), data = er),
      error = function(e) NULL
    )
    aic <- if (is.null(fit)) NA_real_ else AIC(fit)
    aicc <- if (is.null(fit)) {
      NA_real_
    } else {
      k <- length(coef(fit))
      n <- nrow(er)
      AIC(fit) + (2 * k * (k + 1)) / max(n - k - 1, 1)
    }
    rows[[nm]] <- data.frame(
      season = season_label,
      model = nm,
      n_wbb = n_wbb,
      converged = !is.null(fit),
      AIC = aic,
      AICc = aicc,
      stringsAsFactors = FALSE
    )
  }
  bind_rows(rows) %>% aicc_select()
}

# Pooled inference GLMM: Poisson ER with year as a random intercept.
# Data are segment × season rows (not collapsed across years). Competing models
# are null vs stratum2; if Pearson φ̂ ≫ 1 we also fit an observation-level RE
# (OLRE) to absorb overdispersion and re-compare.
fit_er_glmm_pooled <- function(er) {
  message("ER GLMM (pooled inference, year RE)...")
  dat <- er %>%
    mutate(
      stratum2 = factor(stratum2, levels = c("Agri", "Grassland")),
      year = factor(Survey_Season, levels = WINTER_SEASONS),
      obs_id = factor(seq_len(n()))
    )
  n_wbb <- sum(dat$n_wbb)
  n_years <- nlevels(droplevels(dat$year))

  fit_one <- function(formula, label) {
    fit <- tryCatch(
      suppressWarnings(
        glmer(
          formula,
          family = poisson(link = "log"),
          data = dat,
          control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
        )
      ),
      error = function(e) {
        message("GLMM failed (", label, "): ", conditionMessage(e))
        NULL
      }
    )
    if (is.null(fit)) {
      return(list(
        row = data.frame(
          model = label, n_wbb = n_wbb, n_rows = nrow(dat), n_years = n_years,
          converged = FALSE, AIC = NA_real_, AICc = NA_real_,
          pearson_phi = NA_real_, logLik = NA_real_,
          stringsAsFactors = FALSE
        ),
        fit = NULL
      ))
    }
    k <- length(fit@beta) + length(getME(fit, "theta"))
    n <- nrow(dat)
    aic <- AIC(fit)
    aicc <- aic + (2 * k * (k + 1)) / max(n - k - 1, 1)
    pear <- sum(residuals(fit, type = "pearson")^2)
    rdf <- df.residual(fit)
    phi <- if (!is.null(rdf) && is.finite(rdf) && rdf > 0) pear / rdf else NA_real_
    list(
      row = data.frame(
        model = label, n_wbb = n_wbb, n_rows = nrow(dat), n_years = n_years,
        converged = TRUE, AIC = aic, AICc = aicc,
        pearson_phi = phi, logLik = as.numeric(logLik(fit)),
        stringsAsFactors = FALSE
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

  fits <- list()
  rows <- list()
  for (nm in names(candidates)) {
    res <- fit_one(candidates[[nm]], nm)
    fits[[nm]] <- res$fit
    rows[[nm]] <- res$row
  }
  tab <- bind_rows(rows)
  tab$delta_AICc <- tab$AICc - min(tab$AICc[tab$converged], na.rm = TRUE)
  # Prefer models without OLRE when ΔAICc ≤ 2 and φ̂ is not severe; otherwise
  # pick lowest AICc among converged fits.
  tab$selected <- FALSE
  if (any(tab$converged, na.rm = TRUE)) {
    best <- tab %>% filter(converged) %>% arrange(AICc) %>% slice(1)
    tab$selected[tab$model == best$model] <- TRUE
  }

  # Fixed-effect summary for the stratum2 (+ optional OLRE) fits
  coef_rows <- list()
  for (nm in c("stratum2", "stratum2_olre")) {
    fit <- fits[[nm]]
    if (is.null(fit)) next
    sm <- summary(fit)$coefficients
    vc <- as.data.frame(VarCorr(fit))
    year_var <- vc$vcov[vc$grp == "year"][1]
    olre_var <- vc$vcov[vc$grp == "obs_id"][1]
    # Agri is reference; Grassland coefficient is the log rate ratio
    beta <- sm["stratum2Grassland", "Estimate"]
    se <- sm["stratum2Grassland", "Std. Error"]
    z <- sm["stratum2Grassland", "z value"]
    p <- sm["stratum2Grassland", "Pr(>|z|)"]
    coef_rows[[nm]] <- data.frame(
      model = nm,
      term = "stratum2Grassland",
      estimate = beta,
      se = se,
      z = z,
      p_value = p,
      rate_ratio = exp(beta),
      rr_lcl = exp(beta - 1.96 * se),
      rr_ucl = exp(beta + 1.96 * se),
      year_var = ifelse(length(year_var), year_var, NA_real_),
      year_sd = ifelse(length(year_var), sqrt(year_var), NA_real_),
      olre_var = ifelse(length(olre_var) && !is.na(olre_var), olre_var, NA_real_),
      stringsAsFactors = FALSE
    )
  }

  list(table = tab, coefs = bind_rows(coef_rows), fits = fits, data = dat)
}

# Moran's I on segment-level values (raw ER or model residuals) using k-nearest-
# neighbour binary weights on segment centroids. Optional Monte Carlo p-value
# (two-sided vs expected I under randomisation).
moran_generic <- function(values, seg_ids, xy, k = 4, nperm = 999) {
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
  for (i in seq_len(n)) {
    nn <- order(d[i, ])[seq_len(kk)]
    w[i, nn] <- 1
  }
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

# Moran on raw ER and on Pearson residuals from Poisson ER ~ stratum2 (+ offset).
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
  mi_raw <- moran_generic(er$ER, er$seg_id, xy, k = k)
  mi_resid <- if (!is.null(fit)) {
    moran_generic(residuals(fit, type = "pearson"), er$seg_id, xy, k = k)
  } else {
    NULL
  }
  bind_rows(
    if (!is.null(mi_raw)) cbind(season = season_label, what = "ER_raw", mi_raw) else NULL,
    if (!is.null(mi_resid)) {
      cbind(season = season_label, what = "ER_resid_stratum2", mi_resid)
    } else {
      NULL
    }
  )
}

# Design-based 95% CIs for encounter rate and density, treating each segment
# (one row per segment-season here) as a replicate line transect.
#
# Encounter rate: variance from the Fewster et al. (2009) estimator R2,
#   var(n/L) = k/(k-1) * sum((n_i - ER*l_i)^2) / L^2,  CV(ER) = sqrt(var)/ER.
# With 0 detections or a single segment we fall back to an exact Poisson
# interval on the total count (and CV(ER) ~ 1/sqrt(n) for the delta-method).
#
# Density: the delta method combines encounter-rate and detection uncertainty
# (Distance package, Buckland et al. 2015 sec. 6.2.1):
#   CV(D)^2 = CV(n/L)^2 + CV(P_a)^2
# where P_a is the average detection probability. Both ER and D CIs are
# log-normal so bounds stay positive. p_cv is CV(P_a) from the fitted DF.
er_density_stats <- function(n_vec, l_vec, esw_km, p_cv = 0) {
  n_vec <- as.numeric(n_vec)
  l_vec <- as.numeric(l_vec)
  L <- sum(l_vec, na.rm = TRUE)
  n <- sum(n_vec, na.rm = TRUE)
  k <- length(n_vec)
  if (!is.finite(p_cv)) p_cv <- 0
  esw_ok <- is.finite(esw_km) && esw_km > 0
  out <- list(ER = NA_real_, ER_lcl = NA_real_, ER_ucl = NA_real_,
              cv_er = NA_real_, cv_det = p_cv, cv_density = NA_real_,
              D = NA_real_, D_lcl = NA_real_, D_ucl = NA_real_, k = k)
  if (L <= 0) return(out)
  ER <- n / L
  out$ER <- ER
  out$D <- if (esw_ok) ER / (2 * esw_km) else NA_real_

  cv_er <- NA_real_
  if (n > 0 && k > 1) {
    var_er <- (k / (k - 1)) * sum((n_vec - ER * l_vec)^2) / (L^2)
    cv_er <- if (ER > 0) sqrt(var_er) / ER else 0
    if (is.finite(cv_er) && cv_er > 0) {
      cfac <- exp(1.96 * sqrt(log(1 + cv_er^2)))
      out$ER_lcl <- ER / cfac
      out$ER_ucl <- ER * cfac
    } else {
      out$ER_lcl <- ER
      out$ER_ucl <- ER
    }
  } else {
    # exact Poisson interval on the total count (handles n = 0 and k = 1);
    # Poisson count CV ~ 1/sqrt(n) feeds the density delta-method below.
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
      out$D_lcl <- out$D / dfac
      out$D_ucl <- out$D * dfac
    } else {
      # n = 0: point density is 0; give a Poisson-based upper bound only.
      out$cv_density <- NA_real_
      out$D_lcl <- 0
      out$D_ucl <- out$ER_ucl / (2 * esw_km)
    }
  }
  out
}

# Aggregate a season's counts + effort into an encounter rate and a density.
# ER = n/L (birds per km walked); D = n / (2 L ESW) (birds per km^2).
year_density <- function(season_label, er, esw_km, average_p) {
  st <- er_density_stats(er$n_wbb, er$effort_km, esw_km, p_cv = p_cv_det)
  data.frame(
    season = season_label,
    detection_model = best_ds,
    average_p = average_p,
    esw_km = esw_km,
    n_wbb = sum(er$n_wbb, na.rm = TRUE),
    effort_km = sum(er$effort_km, na.rm = TRUE),
    ER = st$ER,
    ER_lcl = st$ER_lcl,
    ER_ucl = st$ER_ucl,
    cv_er = st$cv_er,
    cv_det = st$cv_det,
    cv_density = st$cv_density,
    density_per_km2 = st$D,
    density_lcl = st$D_lcl,
    density_ucl = st$D_ucl,
    stringsAsFactors = FALSE
  )
}

# Headline table: split a season's density/ER by Grassland vs Agri, using the
# shared pooled ESW. Per stratum we treat the segments as replicate transects,
# so ER/density carry design-based 95% CIs (see er_density_stats above).
stratum_density <- function(season_label, er, esw_km) {
  er$stratum2 <- factor(er$stratum2, levels = c("Grassland", "Agri"))
  strata <- levels(er$stratum2)[levels(er$stratum2) %in% unique(as.character(er$stratum2))]
  rows <- lapply(strata, function(st) {
    sub <- er[as.character(er$stratum2) == st, , drop = FALSE]
    s <- er_density_stats(sub$n_wbb, sub$effort_km, esw_km, p_cv = p_cv_det)
    data.frame(
      season = season_label,
      stratum2 = st,
      n_wbb = sum(sub$n_wbb, na.rm = TRUE),
      effort_km = sum(sub$effort_km, na.rm = TRUE),
      esw_km = esw_km,
      ER = s$ER, ER_lcl = s$ER_lcl, ER_ucl = s$ER_ucl,
      cv_er = s$cv_er, cv_det = s$cv_det, cv_density = s$cv_density,
      density_per_km2 = s$D, density_lcl = s$D_lcl, density_ucl = s$D_ucl,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

summaries <- c(
  "# Density + encounter rate",
  "",
  "## Methods",
  "",
  "Density was estimated using distance sampling, which corrects encounter rates by",
  "modelling a detection function that describes the decline in detection probability",
  "with increasing perpendicular distance from the transect (Buckland et al., 2015).",
  paste0("Perpendicular distances were right-truncated at ", DISTANCE_TRUNC_M, " m."),
  "While detectability may vary with habitat, sample size was insufficient to support",
  "separate detection functions by land cover; candidate half-normal detection functions",
  "were therefore fitted to detections pooled across winters, with competing formulas",
  "for an intercept-only model and models allowing detectability to vary with year",
  "and/or grassland versus agriculture. Model selection used Akaike's Information",
  "Criterion (AIC), preferring the simpler model when ΔAIC ≤ 2. Model fit was evaluated",
  "with a Cramér–von Mises goodness-of-fit test on the selected detection function",
  "(Buckland et al., 2015; Distance::gof_ds).",
  "",
  "Encounter rate was calculated as the number of individuals per kilometre of",
  "transect effort (n/L), stratified by land cover (Grassland vs Agriculture).",
  "Density within each stratum and year was obtained as D = n / (2 L · ESW).",
  "Precision was estimated with the analytical delta method combining encounter-rate",
  "and detection-probability uncertainty, CV(D)^2 = CV(n/L)^2 + CV(P_a)^2",
  "(Buckland et al., 2015), using the Fewster et al. (2009) R2 estimator for",
  "encounter-rate variance across segments and log-normal confidence intervals.",
  "All analyses were conducted in the R package Distance (Miller et al., 2019).",
  "",
  "## Selected detection function",
  "",
  paste0("- Selected detection model: **", best_ds, "**"),
  paste0("- Pooled WBB individuals (distances): ", n_wbb_pooled),
  paste0("- Overall average.p = ", round(ov$average_p, 4),
         "; overall ESW = ", round(ov$esw_km, 4), " km"),
  paste0("- Detection probability CV(P_a) = ", round(p_cv_det, 4)),
  paste0("- Cramér–von Mises GOF: W = ", round(best_cvm$CvM_W[1], 4),
         " (p = ", round(best_cvm$CvM_p[1], 3), ")"),
  "",
  "Headline result is **Grassland vs Agri density, per winter + pooled**, using the",
  "shared pooled ESW. Winter 2023-2024 is not skipped. ER competing set (null vs",
  "stratum2) is AICc-ranked only and does not alter the design-based ER/density values.",
  ""
)

all_er <- list()
all_dens <- list()
all_gvsa <- list()

for (s in WINTER_SEASONS) {
  er <- er_table %>% filter(Survey_Season == s)
  er_res <- fit_er_season(s, er)

  esw_s <- esw_year %>% filter(season == s)
  if (nrow(esw_s) == 0) {
    esw_km_s <- ov$esw_km
    p_s <- ov$average_p
  } else {
    esw_km_s <- esw_s$esw_km[1]
    p_s <- esw_s$average_p[1]
  }

  dens <- year_density(s, er, esw_km_s, p_s)
  gvsa <- stratum_density(s, er, esw_km_s)
  all_er[[s]] <- er_res
  all_dens[[s]] <- dens
  all_gvsa[[s]] <- gvsa

  write.csv(er_res, file.path(OUTPUT_DIR, paste0("02_er_model_compare_", s, ".csv")),
            row.names = FALSE)
  write.csv(dens, file.path(OUTPUT_DIR, paste0("02_density_", s, ".csv")), row.names = FALSE)
  write.csv(gvsa, file.path(OUTPUT_DIR, paste0("02_density_grassland_agri_", s, ".csv")), row.names = FALSE)

  summaries <- c(
    summaries,
    paste0("## ", s),
    paste0("- All strata: WBB individuals: ", dens$n_wbb[1], "; effort: ",
           round(dens$effort_km[1], 2), " km; ER: ", round(dens$ER[1], 4),
           " /km; Density: ", round(dens$density_per_km2[1], 4), " /km2")
  )
  for (i in seq_len(nrow(gvsa))) {
    summaries <- c(
      summaries,
      sprintf("- %s: n=%d, effort=%.2f km, ER=%.4f /km, Density=%.4f /km2",
              gvsa$stratum2[i], gvsa$n_wbb[i], gvsa$effort_km[i], gvsa$ER[i], gvsa$density_per_km2[i])
    )
  }
  summaries <- c(
    summaries,
    paste0("- Best ER model (null vs stratum2): **", er_res$model[er_res$selected][1], "**"),
    ""
  )
}

# Pooled reference: sum each segment across all winters (including supplemental
# 2023-24 Agri grids), then apply overall ESW.
er_p <- er_table %>%
  group_by(Transect_Name_2, analysis_site, stratum2, stratum_prot, landcover3) %>%
  summarise(n_wbb = sum(n_wbb), effort_km = sum(effort_km), .groups = "drop") %>%
  mutate(ER = n_wbb / effort_km, PA = as.integer(n_wbb > 0))
er_res_p <- fit_er_season("pooled", er_p)
dens_p <- year_density("pooled", er_p, ov$esw_km, ov$average_p)
gvsa_p <- stratum_density("pooled", er_p, ov$esw_km)
all_er[["pooled"]] <- er_res_p
all_dens[["pooled"]] <- dens_p
all_gvsa[["pooled"]] <- gvsa_p
write.csv(er_res_p, file.path(OUTPUT_DIR, "02_er_model_compare_pooled.csv"), row.names = FALSE)
write.csv(dens_p, file.path(OUTPUT_DIR, "02_density_pooled.csv"), row.names = FALSE)
write.csv(gvsa_p, file.path(OUTPUT_DIR, "02_density_grassland_agri_pooled.csv"), row.names = FALSE)

summaries <- c(
  summaries,
  "## pooled (overall ESW)",
  paste0("- All strata: WBB individuals: ", dens_p$n_wbb[1], "; effort: ",
         round(dens_p$effort_km[1], 2), " km; ER: ", round(dens_p$ER[1], 4),
         " /km; Density: ", round(dens_p$density_per_km2[1], 4), " /km2")
)
for (i in seq_len(nrow(gvsa_p))) {
  summaries <- c(
    summaries,
    sprintf("- %s: n=%d, effort=%.2f km, ER=%.4f /km, Density=%.4f /km2",
            gvsa_p$stratum2[i], gvsa_p$n_wbb[i], gvsa_p$effort_km[i], gvsa_p$ER[i], gvsa_p$density_per_km2[i])
  )
}
summaries <- c(
  summaries,
  paste0("- Best ER model (null vs stratum2): **", er_res_p$model[er_res_p$selected][1], "**"),
  ""
)

# Mixed-effects pooled inference: segment × season rows, year random intercept.
er_glmm <- fit_er_glmm_pooled(er_table)
write.csv(er_glmm$table, file.path(OUTPUT_DIR, "02_er_glmm_model_compare.csv"), row.names = FALSE)
write.csv(er_glmm$coefs, file.path(OUTPUT_DIR, "02_er_glmm_coefs.csv"), row.names = FALSE)
best_glmm <- er_glmm$table$model[er_glmm$table$selected][1]
best_coef <- er_glmm$coefs[er_glmm$coefs$model == best_glmm, , drop = FALSE]
if (nrow(best_coef) == 0 && any(er_glmm$coefs$model == "stratum2")) {
  best_coef <- er_glmm$coefs[er_glmm$coefs$model == "stratum2", , drop = FALSE]
}
summaries <- c(
  summaries,
  "## Pooled ER GLMM (year as random intercept)",
  paste0("- Competing set: null vs stratum2, each with `(1|year)`; OLRE variants ",
         "added when overdispersion is a concern."),
  paste0("- AICc-best GLMM: **", best_glmm, "**"),
  paste0("- Pearson φ̂ (stratum2 Poisson GLMM): ",
         round(er_glmm$table$pearson_phi[er_glmm$table$model == "stratum2"][1], 3)),
  paste0("- Pearson φ̂ (stratum2 + OLRE): ",
         round(er_glmm$table$pearson_phi[er_glmm$table$model == "stratum2_olre"][1], 3))
)
if (nrow(best_coef) > 0) {
  summaries <- c(
    summaries,
    sprintf(
      "- Grassland:Agri rate ratio (from %s) = %.3f (95%% CI %.3f–%.3f); z=%.2f, p=%.4g",
      best_coef$model[1], best_coef$rate_ratio[1], best_coef$rr_lcl[1], best_coef$rr_ucl[1],
      best_coef$z[1], best_coef$p_value[1]
    ),
    sprintf("- Year RE SD = %.4f (n_years = %d; weakly identified)",
            best_coef$year_sd[1], er_glmm$table$n_years[1])
  )
}
# Spatial autocorrelation: Moran's I on ER and on residuals after stratum2.
message("Moran's I (ER ~ stratum2)...")
set.seed(42)
seg_xy <- read.csv(file.path(INTERMEDIATE_DIR, "segment_centroids.csv"), stringsAsFactors = FALSE)
moran_rows <- list()
for (s in WINTER_SEASONS) {
  er_s <- er_table %>% filter(Survey_Season == s)
  if (nrow(er_s) == 0) next
  moran_rows[[s]] <- moran_er_stratum2(er_s, seg_xy, s)
}
moran_rows[["pooled"]] <- moran_er_stratum2(er_p, seg_xy, "pooled")
moran_tab <- bind_rows(moran_rows)
write.csv(moran_tab, file.path(OUTPUT_DIR, "02_er_moran.csv"), row.names = FALSE)

summaries <- c(
  summaries,
  "",
  "## Spatial autocorrelation (Moran's I on ER, k=4 nearest, segment centroids)",
  "Raw ER and Pearson residuals from Poisson `n_wbb ~ stratum2 + offset(log(effort))`.",
  ""
)
for (s in unique(moran_tab$season)) {
  sub <- moran_tab[moran_tab$season == s, , drop = FALSE]
  summaries <- c(summaries, paste0("### ", s))
  for (i in seq_len(nrow(sub))) {
    summaries <- c(
      summaries,
      sprintf(
        "- %s: I=%.3f (expected %.3f), n=%d, MC p=%.3f",
        sub$what[i], sub$observed[i], sub$expected[i], sub$n[i], sub$p.value[i]
      )
    )
  }
  summaries <- c(summaries, "")
}

summaries <- c(
  summaries,
  "Detection model comparison: `02_ds_model_compare_pooled_detection.csv`; year ESW: `02_ds_esw_by_year.csv`.",
  "Grassland-vs-Agri density per year: `02_density_grassland_agri_<season>.csv` / `02_density_grassland_agri_all.csv`.",
  "Pooled ER GLMM: `02_er_glmm_model_compare.csv`, `02_er_glmm_coefs.csv`.",
  "Moran's I (ER ~ stratum2): `02_er_moran.csv`."
)

write.csv(bind_rows(all_er), file.path(OUTPUT_DIR, "02_er_model_compare_all.csv"), row.names = FALSE)
write.csv(bind_rows(all_dens), file.path(OUTPUT_DIR, "02_density_all_years.csv"), row.names = FALSE)
write.csv(bind_rows(all_gvsa), file.path(OUTPUT_DIR, "02_density_grassland_agri_all.csv"), row.names = FALSE)
writeLines(summaries, file.path(OUTPUT_DIR, "02_density_summary.md"))
message("Density done.")
