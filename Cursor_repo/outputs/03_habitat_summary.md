# Habitat drivers (Winter 2023-2024, segment level)

- Segments with habitat + bird data: 66 (design: 63; adaptive-cluster: 3)
- WBB-positive segments: 8

Grassland/Agri here (`field_stratum2`) is derived from the habitat form's own
field-recorded dominant land cover, NOT the design `stratum2` used in 01/02/04,
so adaptive-cluster segments (outside the design lists) can be classified too.

Competing set capped at <=2 predictor terms (only ~8 WBB-positive segments);
treat results as exploratory / hypothesis-generating.

## Presence/Absence
- Best model: **disturb_field_stratum2** (AICc=43.48)

## Encounter rate (Poisson + effort offset)
- Best model: **disturb_field_stratum2** (AICc=55.21)

## Spatial autocorrelation (Moran's I, k=4 nearest, segment centroids)
- PA (raw): -0.015 (expected -0.015), n=66
- PA residuals (best model, disturb_field_stratum2): -0.098 (expected -0.015), n=66

Full candidate tables: `03_habitat_PA_models.csv`, `03_habitat_ER_models.csv`.
Best-model coefficients: `03_habitat_PA_best_coefs.csv`, `03_habitat_ER_best_coefs.csv`.
Moran's I: `03_habitat_moran.csv`.
