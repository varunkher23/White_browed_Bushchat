# =============================================================================
# 03_habitat_association.R — competing habitat-strata GLMMs (PA + ER)
# =============================================================================
# Pooled segment × year; year RE. Hypotheses: null / stratum2 / stratum_prot /
# landcover3. AICc + parsimony (Δ≤2 → fewer stratum terms).
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(lme4)
})

source("Cursor_repo/config.R")
ensure_dirs()

dat <- read.csv(file.path(INTERMEDIATE_DIR, "segment_ER.csv"),
                stringsAsFactors = FALSE) %>%
  filter(Survey_Season %in% WINTER_SEASONS) %>%
  mutate(
    seg_id = as.character(Transect_Name_2),
    year = factor(Survey_Season, levels = WINTER_SEASONS),
    stratum2 = factor(stratum2, levels = c("Grassland", "Agri")),
    stratum_prot = factor(stratum_prot, levels = c("OG", "PG", "AG")),
    landcover3 = factor(landcover3, levels = c("RG", "PG", "RL", "CL")),
    PA = as.integer(PA),
    n_wbb = as.numeric(n_wbb),
    effort_km = as.numeric(effort_km)
  ) %>%
  filter(!is.na(landcover3), !is.na(stratum2), !is.na(stratum_prot),
         is.finite(effort_km), effort_km > 0)

write.csv(dat, file.path(INTERMEDIATE_DIR, "habitat_bird_segment.csv"), row.names = FALSE)
message("Habitat n=", nrow(dat), "; years=", nlevels(droplevels(dat$year)),
        "; PA+=", sum(dat$PA), "; n_wbb=", sum(dat$n_wbb))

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
hyp_lab <- c(
  null = "No stratum effect",
  stratum2 = "Agri vs Grassland",
  stratum_prot = "AG vs PG vs OG",
  landcover3 = "CL / PG / RG / RL"
)

fit_competing <- function(resp_type, formulas) {
  ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
  fam <- if (resp_type == "PA") binomial(link = "logit") else poisson(link = "log")
  fits <- list(); rows <- list()
  for (nm in names(formulas)) {
    fit <- tryCatch(
      suppressWarnings(glmer(formulas[[nm]], family = fam, data = dat, control = ctrl)),
      error = function(e) {
        message(resp_type, " GLMM failed (", nm, "): ", conditionMessage(e))
        NULL
      }
    )
    fits[[nm]] <- fit
    converged <- !is.null(fit)
    if (converged) {
      cc <- fit@optinfo$conv$opt
      if (!is.null(cc) && !identical(cc, 0L) && !identical(cc, 0)) converged <- FALSE
    }
    rows[[nm]] <- data.frame(
      response = resp_type, model = nm,
      hypothesis = unname(hyp_lab[nm]),
      formula = paste(deparse(formulas[[nm]]), collapse = ""),
      n_terms = model_complexity[[nm]],
      converged = converged,
      AICc = if (is.null(fit)) NA_real_ else aicc(fit),
      stringsAsFactors = FALSE
    )
  }
  list(table = select_parsimony(bind_rows(rows), "AICc", model_complexity), fits = fits)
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
    estimate = cf[, "Estimate"], se = cf[, "Std. Error"],
    z = cf[, "z value"], p = cf[, "Pr(>|z|)"],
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

# Moran's I on segment-mean PA (+ residuals of best PA model)
seg_xy <- read.csv(file.path(INTERMEDIATE_DIR, "segment_centroids.csv"),
                   stringsAsFactors = FALSE)
pa_seg <- dat %>% group_by(seg_id) %>% summarise(PA_mean = mean(PA), .groups = "drop")
mi_pa <- moran_knn(pa_seg$PA_mean, pa_seg$seg_id, seg_xy)
mi_pa_resid <- NULL
if (!is.null(pa_res$fits[[pa_best_name]])) {
  resid_seg <- dat %>%
    mutate(resid = residuals(pa_res$fits[[pa_best_name]], type = "pearson")) %>%
    group_by(seg_id) %>%
    summarise(resid_mean = mean(resid), .groups = "drop")
  mi_pa_resid <- moran_knn(resid_seg$resid_mean, resid_seg$seg_id, seg_xy)
}
moran_tab <- bind_rows(
  if (!is.null(mi_pa)) cbind(what = "PA_mean_across_years", mi_pa),
  if (!is.null(mi_pa_resid)) cbind(what = paste0("PA_resid_", pa_best_name), mi_pa_resid)
)
write.csv(moran_tab, file.path(OUTPUT_DIR, "03_habitat_moran.csv"), row.names = FALSE)

n_by <- function(x) {
  t <- table(x)
  paste(sprintf("%s=%d", names(t), as.integer(t)), collapse = ", ")
}
summ <- c(
  "# Habitat-strata association (pooled winters, year RE)", "",
  paste0("- Rows: ", nrow(dat), "; segments: ", n_distinct(dat$seg_id),
         "; years: ", nlevels(droplevels(dat$year))),
  paste0("- PA+: ", sum(dat$PA), "; individuals: ", sum(dat$n_wbb)),
  paste0("- stratum2: ", n_by(dat$stratum2)),
  paste0("- stratum_prot: ", n_by(dat$stratum_prot)),
  paste0("- landcover3: ", n_by(dat$landcover3)), "",
  paste0("## PA best: **", pa_best_name, "** (AICc=",
         round(pa_res$table$AICc[pa_res$table$selected][1], 2), ")"),
  paste0("## ER best: **", er_best_name, "** (AICc=",
         round(er_res$table$AICc[er_res$table$selected][1], 2), ")"), "",
  "## Moran's I (k=4)",
  if (!is.null(mi_pa)) {
    paste0("- Mean PA: I=", round(mi_pa$observed, 3),
           " (E=", round(mi_pa$expected, 3), "), n=", mi_pa$n)
  } else "- Mean PA: not computed",
  if (!is.null(mi_pa_resid)) {
    paste0("- PA resid (", pa_best_name, "): I=", round(mi_pa_resid$observed, 3),
           " (E=", round(mi_pa_resid$expected, 3), "), n=", mi_pa_resid$n)
  }
)
writeLines(summ, file.path(OUTPUT_DIR, "03_habitat_summary.md"))
message("Habitat done. PA=", pa_best_name, "; ER=", er_best_name)
