# Density + encounter rate

## Methods

Density was estimated using distance sampling, which corrects encounter rates by
modelling a detection function that describes the decline in detection probability
with increasing perpendicular distance from the transect (Buckland et al., 2015).
Perpendicular distances were right-truncated at 100 m.
While detectability may vary with habitat, sample size was insufficient to support
separate detection functions by land cover; candidate half-normal detection functions
were therefore fitted to detections pooled across winters, with competing formulas
for an intercept-only model and models allowing detectability to vary with year
and/or grassland versus agriculture. Model selection used Akaike's Information
Criterion (AIC), preferring the simpler model when ΔAIC ≤ 2. Model fit was evaluated
with a Cramér–von Mises goodness-of-fit test on the selected detection function
(Buckland et al., 2015; Distance::gof_ds).

Encounter rate was calculated as the number of individuals per kilometre of
transect effort (n/L), stratified by land cover (Grassland vs Agriculture).
Density within each stratum and year was obtained as D = n / (2 L · ESW).
Precision was estimated with the analytical delta method combining encounter-rate
and detection-probability uncertainty, CV(D)^2 = CV(n/L)^2 + CV(P_a)^2
(Buckland et al., 2015), using the Fewster et al. (2009) R2 estimator for
encounter-rate variance across segments and log-normal confidence intervals.
All analyses were conducted in the R package Distance (Miller et al., 2019).

## Selected detection function

- Selected detection model: **null**
- Pooled WBB individuals (distances): 75
- Overall average.p = 0.4697; overall ESW = 0.047 km
- Detection probability CV(P_a) = 0.0946
- Cramér–von Mises GOF: W = 0.0478 (p = 0.89)

Headline result is **Grassland vs Agri density, per winter + pooled**, using the
shared pooled ESW. Winter 2023-2024 is not skipped. ER competing set (null vs
stratum2) is AICc-ranked only and does not alter the design-based ER/density values.

## Winter_2021-2022
- All strata: WBB individuals: 25; effort: 107.71 km; ER: 0.2321 /km; Density: 2.4708 /km2
- Grassland: n=23, effort=71.74 km, ER=0.3206 /km, Density=3.4129 /km2
- Agri: n=2, effort=35.97 km, ER=0.0556 /km, Density=0.5919 /km2
- Best ER model (null vs stratum2): **stratum2**

## Winter_2022-2023
- All strata: WBB individuals: 20; effort: 78.39 km; ER: 0.2551 /km; Density: 2.716 /km2
- Grassland: n=15, effort=45.61 km, ER=0.3289 /km, Density=3.5012 /km2
- Agri: n=5, effort=32.78 km, ER=0.1525 /km, Density=1.6237 /km2
- Best ER model (null vs stratum2): **null**

## Winter_2023-2024
- All strata: WBB individuals: 17; effort: 90.43 km; ER: 0.188 /km; Density: 2.0012 /km2
- Grassland: n=11, effort=47.42 km, ER=0.2320 /km, Density=2.4693 /km2
- Agri: n=6, effort=43.01 km, ER=0.1395 /km, Density=1.4850 /km2
- Best ER model (null vs stratum2): **null**

## Winter_2024-2025
- All strata: WBB individuals: 15; effort: 50.78 km; ER: 0.2954 /km; Density: 3.1441 /km2
- Grassland: n=12, effort=32.37 km, ER=0.3707 /km, Density=3.9464 /km2
- Agri: n=3, effort=18.42 km, ER=0.1629 /km, Density=1.7341 /km2
- Best ER model (null vs stratum2): **null**

## pooled (overall ESW)
- All strata: WBB individuals: 77; effort: 327.31 km; ER: 0.2353 /km; Density: 2.5043 /km2
- Grassland: n=61, effort=197.13 km, ER=0.3094 /km, Density=3.2940 /km2
- Agri: n=16, effort=130.18 km, ER=0.1229 /km, Density=1.3084 /km2
- Best ER model (null vs stratum2): **stratum2**

## Pooled ER GLMM (year as random intercept)
- Competing set: null vs stratum2, each with `(1|year)`; OLRE variants added when overdispersion is a concern.
- AICc-best GLMM: **stratum2_olre**
- Pearson φ̂ (stratum2 Poisson GLMM): 1.444
- Pearson φ̂ (stratum2 + OLRE): 0.215
- Grassland:Agri rate ratio (from stratum2_olre) = 2.311 (95% CI 1.095–4.875); z=2.20, p=0.02784
- Year RE SD = 0.0000 (n_years = 4; weakly identified)

## Spatial autocorrelation (Moran's I on ER, k=4 nearest, segment centroids)
Raw ER and Pearson residuals from Poisson `n_wbb ~ stratum2 + offset(log(effort))`.

### Winter_2021-2022
- ER_raw: I=0.037 (expected -0.017), n=60, MC p=0.449
- ER_resid_stratum2: I=-0.055 (expected -0.017), n=60, MC p=0.623

### Winter_2022-2023
- ER_raw: I=0.144 (expected -0.013), n=79, MC p=0.024
- ER_resid_stratum2: I=0.180 (expected -0.013), n=79, MC p=0.015

### Winter_2023-2024
- ER_raw: I=0.085 (expected -0.011), n=95, MC p=0.103
- ER_resid_stratum2: I=0.091 (expected -0.011), n=95, MC p=0.098

### Winter_2024-2025
- ER_raw: I=0.145 (expected -0.014), n=70, MC p=0.033
- ER_resid_stratum2: I=0.118 (expected -0.014), n=70, MC p=0.046

### pooled
- ER_raw: I=0.253 (expected -0.011), n=95, MC p=0.001
- ER_resid_stratum2: I=0.202 (expected -0.011), n=95, MC p=0.008

Detection model comparison: `02_ds_model_compare_pooled_detection.csv`; year ESW: `02_ds_esw_by_year.csv`.
Grassland-vs-Agri density per year: `02_density_grassland_agri_<season>.csv` / `02_density_grassland_agri_all.csv`.
Pooled ER GLMM: `02_er_glmm_model_compare.csv`, `02_er_glmm_coefs.csv`.
Moran's I (ER ~ stratum2): `02_er_moran.csv`.
