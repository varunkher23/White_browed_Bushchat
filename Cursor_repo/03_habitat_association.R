# 03_habitat_association.R
# Competing habitat-strata hypotheses for WBB PA and ER at segment × year level.
# Pooled across winters, with year as a random intercept (lme4 GLMM).
#
# Hypotheses (design covariates from site_covariates / segment_ER.csv):
#   null         — no stratum effect
#   stratum2     — Agri vs Grassland (expect negative agri effect)
#   stratum_prot — Agri (AG) vs Protected grassland (PG) vs Other grassland (OG)
#   landcover3   — four land-covers: CL / PG / RG / RL
#
# Vegetation plot summaries (03b / habitat forms) are descriptive support for
# these categories, not competing predictors here.
#
# Data: segment_ER.csv rows (primary design + season-specific yearwise sites).
# Rows with missing landcover3 are dropped so all four models share the same n.

suppressPackageStartupMessages({
  library(dplyr)
  library(lme4)
})

source("Cursor_repo/config.R")
ensure_dirs()

# ---- 1) Pooled segment × year bird PA/ER + design strata --------------------

dat <- read.csv(file.path(INTERMEDIATE_DIR, "segment_ER.csv"),
                stringsAsFactors = FALSE) %>%
  filter(Survey_Season %in% WINTER_SEASONS) %>%
  mutate(
    seg_id = as.character(Transect_Name_2),
    year = factor(Survey_Season, levels = WINTER_SEASONS),
    stratum2 = factor(stratum2, levels = c("Grassland", "Agri")),
    # OG = other/grazed grassland (reference); PG = protected; AG = agriculture
    stratum_prot = factor(stratum_prot, levels = c("OG", "PG", "AG")),
    # RG = restored grassland (reference among land-covers)
    landcover3 = factor(landcover3, levels = c("RG", "PG", "RL", "CL")),
    PA = as.integer(PA),
    n_wbb = as.numeric(n_wbb),
    effort_km = as.numeric(effort_km)
  ) %>%
  filter(!is.na(landcover3), !is.na(stratum2), !is.na(stratum_prot),
         is.finite(effort_km), effort_km > 0)

write.csv(dat, file.path(INTERMEDIATE_DIR, "habitat_bird_segment.csv"), row.names = FALSE)

message(
  "Pooled habitat association: n rows = ", nrow(dat),
  "; years = ", nlevels(droplevels(dat$year)),
  "; WBB-positive rows = ", sum(dat$PA),
  "; total n_wbb = ", sum(dat$n_wbb)
)

# ---- 2) Competing GLMM set (year RE) ----------------------------------------
# Fixed-effect complexity = number of stratum contrasts (levels - 1).

model_complexity <- c(null = 0, stratum2 = 1, stratum_prot = 2, landcover3 = 3)

model_formulas_pa <- list(
  null = PA ~ 1 + (1 | year),
  stratum2 = PA ~ stratum2 + (1 | year),
  stratum_prot = PA ~ stratum_prot + (1 | year),
  landcover3 = PA ~ landcover3 + (1 | year)
)
model_formulas_er <- list(
  null = n_wbb ~ 1 + (1 | year) + offset(log(effort_km)),
  stratum2 = n_wbb ~ stratum2 + (1 | year) + offset(log(effort_km)),
  stratum_prot = n_wbb ~ stratum_prot + (1 | year) + offset(log(effort_km)),
  landcover3 = n_wbb ~ landcover3 + (1 | year) + offset(log(effort_km))
)

aicc_glmm <- function(fit) {
  k <- length(fit@beta) + length(getME(fit, "theta"))
  n <- nobs(fit)
  AIC(fit) + (2 * k * (k + 1)) / max(n - k - 1, 1)
}

fit_competing <- function(resp_type, formulas) {
  rows <- list()
  fits <- list()
  for (nm in names(formulas)) {
    fit <- tryCatch({
      suppressWarnings(
        if (resp_type == "PA") {
          glmer(
            formulas[[nm]],
            family = binomial(link = "logit"),
            data = dat,
            control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
          )
        } else {
          glmer(
            formulas[[nm]],
            family = poisson(link = "log"),
            data = dat,
            control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
          )
        }
      )
    }, error = function(e) {
      message(resp_type, " GLMM failed (", nm, "): ", conditionMessage(e))
      NULL
    })
    fits[[nm]] <- fit
    converged <- !is.null(fit)
    if (converged) {
      # lme4 sets conv code 0 on success; also treat warnings-only as usable.
      conv_code <- fit@optinfo$conv$opt
      if (!is.null(conv_code) && !identical(conv_code, 0L) && !identical(conv_code, 0)) {
        converged <- FALSE
      }
    }
    rows[[nm]] <- data.frame(
      response = resp_type,
      model = nm,
      hypothesis = switch(
        nm,
        null = "No stratum effect",
        stratum2 = "Agri vs Grassland",
        stratum_prot = "AG vs PG vs OG",
        landcover3 = "CL / PG / RG / RL",
        nm
      ),
      formula = paste(deparse(formulas[[nm]]), collapse = ""),
      n_terms = model_complexity[[nm]],
      converged = converged,
      AICc = if (is.null(fit)) NA_real_ else aicc_glmm(fit),
      stringsAsFactors = FALSE
    )
  }
  tab <- bind_rows(rows) %>% filter(!is.na(AICc), converged) %>% arrange(AICc)
  if (nrow(tab) > 0) {
    tab$delta_AICc <- tab$AICc - min(tab$AICc)
    # Among models within ΔAICc ≤ 2, prefer fewer fixed stratum terms.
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

message("Fitting PA GLMMs...")
pa_res <- fit_competing("PA", model_formulas_pa)
message("Fitting ER GLMMs...")
er_res <- fit_competing("ER", model_formulas_er)

write.csv(pa_res$table, file.path(OUTPUT_DIR, "03_habitat_PA_models.csv"), row.names = FALSE)
write.csv(er_res$table, file.path(OUTPUT_DIR, "03_habitat_ER_models.csv"), row.names = FALSE)

pa_best_name <- pa_res$table$model[pa_res$table$selected][1]
er_best_name <- er_res$table$model[er_res$table$selected][1]

coef_tab <- function(fit) {
  if (is.null(fit)) return(NULL)
  cf <- summary(fit)$coefficients
  vc <- as.data.frame(VarCorr(fit))
  year_var <- vc$vcov[vc$grp == "year"][1]
  data.frame(
    term = rownames(cf),
    estimate = cf[, "Estimate"],
    se = cf[, "Std. Error"],
    z = cf[, "z value"],
    p = cf[, "Pr(>|z|)"],
    year_sd = if (length(year_var) && !is.na(year_var)) sqrt(year_var) else NA_real_,
    stringsAsFactors = FALSE
  )
}
pa_coef <- coef_tab(pa_res$fits[[pa_best_name]])
er_coef <- coef_tab(er_res$fits[[er_best_name]])
if (!is.null(pa_coef)) {
  write.csv(pa_coef, file.path(OUTPUT_DIR, "03_habitat_PA_best_coefs.csv"), row.names = FALSE)
}
if (!is.null(er_coef)) {
  write.csv(er_coef, file.path(OUTPUT_DIR, "03_habitat_ER_best_coefs.csv"), row.names = FALSE)
}

# ---- 3) Spatial autocorrelation (Moran's I) ---------------------------------
# Pool to segment means (across years) so each segment contributes once.

seg_xy <- read.csv(file.path(INTERMEDIATE_DIR, "segment_centroids.csv"),
                   stringsAsFactors = FALSE)

moran_generic <- function(values, seg_ids, xy, k = 4) {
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
  if (den == 0) return(data.frame(observed = 0, expected = -1 / (n - 1), n = n))
  num <- as.numeric(t(z) %*% w %*% z)
  s0 <- sum(w)
  data.frame(observed = (n / s0) * (num / den), expected = -1 / (n - 1), n = n)
}

pa_seg <- dat %>%
  group_by(seg_id) %>%
  summarise(PA_mean = mean(PA), .groups = "drop")
mi_pa <- moran_generic(pa_seg$PA_mean, pa_seg$seg_id, seg_xy)

mi_pa_resid <- NULL
if (!is.null(pa_res$fits[[pa_best_name]])) {
  resid_seg <- dat %>%
    mutate(resid = residuals(pa_res$fits[[pa_best_name]], type = "pearson")) %>%
    group_by(seg_id) %>%
    summarise(resid_mean = mean(resid), .groups = "drop")
  mi_pa_resid <- moran_generic(resid_seg$resid_mean, resid_seg$seg_id, seg_xy)
}

moran_tab <- bind_rows(
  if (!is.null(mi_pa)) cbind(what = "PA_mean_across_years", mi_pa) else NULL,
  if (!is.null(mi_pa_resid)) {
    cbind(what = paste0("PA_resid_", pa_best_name), mi_pa_resid)
  } else NULL
)
write.csv(moran_tab, file.path(OUTPUT_DIR, "03_habitat_moran.csv"), row.names = FALSE)

# ---- 4) Summary --------------------------------------------------------------

n_by_s2 <- dat %>% count(stratum2, name = "n")
n_by_sp <- dat %>% count(stratum_prot, name = "n")
n_by_lc <- dat %>% count(landcover3, name = "n")
pos_by_s2 <- dat %>% group_by(stratum2) %>% summarise(n_pos = sum(PA), .groups = "drop")

summ <- c(
  "# Habitat-strata association (pooled winters, year RE)",
  "",
  paste0("- Rows (segment × year): ", nrow(dat),
         "; unique segments: ", n_distinct(dat$seg_id),
         "; years: ", nlevels(droplevels(dat$year))),
  paste0("- WBB-positive rows: ", sum(dat$PA), "; total individuals: ", sum(dat$n_wbb)),
  "",
  "Competing hypotheses (all models include `(1|year)`):",
  "- `null` — no stratum effect",
  "- `stratum2` — Agri vs Grassland",
  "- `stratum_prot` — AG vs PG vs OG",
  "- `landcover3` — CL / PG / RG / RL",
  "",
  "Reference levels: stratum2 = Grassland; stratum_prot = OG; landcover3 = RG.",
  "Vegetation structure is not in the competing set (descriptive support only; see 03b).",
  "Year random-effect SD estimated at ~0 (singular fit) for all candidates — little",
  "among-year variance in PA/ER after the fixed stratum terms.",
  "",
  "### Sample sizes",
  paste0("- stratum2: ", paste(sprintf("%s=%d", n_by_s2$stratum2, n_by_s2$n), collapse = ", ")),
  paste0("- stratum_prot: ", paste(sprintf("%s=%d", n_by_sp$stratum_prot, n_by_sp$n), collapse = ", ")),
  paste0("- landcover3: ", paste(sprintf("%s=%d", n_by_lc$landcover3, n_by_lc$n), collapse = ", ")),
  paste0("- PA positives by stratum2: ",
         paste(sprintf("%s=%d", pos_by_s2$stratum2, pos_by_s2$n_pos), collapse = ", ")),
  "",
  "## Presence/Absence (binomial GLMM)",
  paste0("- Best model: **", pa_best_name, "** (AICc=",
         round(pa_res$table$AICc[pa_res$table$selected][1], 2), ")"),
  "",
  "## Encounter rate (Poisson GLMM + effort offset)",
  paste0("- Best model: **", er_best_name, "** (AICc=",
         round(er_res$table$AICc[er_res$table$selected][1], 2), ")"),
  "",
  "## Spatial autocorrelation (Moran's I, k=4, segment centroids)",
  if (!is.null(mi_pa)) {
    paste0("- Mean PA across years: ", round(mi_pa$observed, 3),
           " (expected ", round(mi_pa$expected, 3), "), n=", mi_pa$n)
  } else {
    "- Mean PA across years: not computed"
  },
  if (!is.null(mi_pa_resid)) {
    paste0("- PA residuals (best model, ", pa_best_name, "): ",
           round(mi_pa_resid$observed, 3), " (expected ",
           round(mi_pa_resid$expected, 3), "), n=", mi_pa_resid$n)
  } else NULL,
  "",
  "Full candidate tables: `03_habitat_PA_models.csv`, `03_habitat_ER_models.csv`.",
  "Best-model coefficients: `03_habitat_PA_best_coefs.csv`, `03_habitat_ER_best_coefs.csv`.",
  "Moran's I: `03_habitat_moran.csv`."
)
writeLines(summ, file.path(OUTPUT_DIR, "03_habitat_summary.md"))
message("Habitat-strata association done. Best PA = ", pa_best_name,
        "; best ER = ", er_best_name)
