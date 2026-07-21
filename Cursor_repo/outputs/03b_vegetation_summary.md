# Vegetation-structure drivers (Winter 2023-2024, segment level)

- Segments: 66; WBB-positive: 8
- Vegetation variables: tree_foliar_vol, tree_density, shrub_volume, shrub_density, understory_richness, grass_cover_frac

- Collinearity check: 2 pair(s) with |r|>0.6; max VIF=9.02
- PCA used (collinearity trigger): PC1 explains 38.1%, PC2 explains 25.6% of variance.

Competing set capped at <=2 predictor terms; treat as exploratory / hypothesis-generating
given only ~8 WBB-positive segments. `grass_cover_frac` excludes 'None' quadrats (bare
ground, not vegetation).

## Presence/Absence
- Best model: **PC1** (AICc=47.92)

## Encounter rate (Poisson + effort offset)
- Best model: **null** (AICc=63.13)

## Spatial autocorrelation (Moran's I, k=4 nearest, segment centroids)
- PA (raw): -0.015 (expected -0.015), n=66
- PA residuals (best model, PC1): 0.008 (expected -0.015), n=66

Full candidate tables: `03b_vegetation_PA_models.csv`, `03b_vegetation_ER_models.csv`.
Correlations: `03b_vegetation_correlations.csv`.
PCA loadings: `03b_vegetation_pca_loadings.csv`.
Moran's I: `03b_vegetation_moran.csv`.
