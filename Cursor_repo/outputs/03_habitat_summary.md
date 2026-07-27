# Habitat-strata association (pooled winters, year RE)

- Rows (segment × year): 304; unique segments: 95; years: 4
- WBB-positive rows: 49; total individuals: 77

Competing hypotheses (all models include `(1|year)`):
- `null` — no stratum effect
- `stratum2` — Agri vs Grassland
- `stratum_prot` — AG vs PG vs OG
- `landcover3` — CL / PG / RG / RL

Reference levels: stratum2 = Grassland; stratum_prot = OG; landcover3 = RG.
Vegetation structure is not in the competing set (descriptive support only; see 03b).
Year random-effect SD estimated at ~0 (singular fit) for all candidates — little
among-year variance in PA/ER after the fixed stratum terms.

### Sample sizes
- stratum2: Grassland=174, Agri=130
- stratum_prot: OG=137, PG=37, AG=130
- landcover3: RG=93, PG=37, RL=44, CL=130
- PA positives by stratum2: Grassland=35, Agri=14

## Presence/Absence (binomial GLMM)
- Best model: **landcover3** (AICc=255.17)

## Encounter rate (Poisson GLMM + effort offset)
- Best model: **landcover3** (AICc=365.48)

## Spatial autocorrelation (Moran's I, k=4, segment centroids)
- Mean PA across years: 0.197 (expected -0.011), n=95
- PA residuals (best model, landcover3): 0.134 (expected -0.011), n=95

Full candidate tables: `03_habitat_PA_models.csv`, `03_habitat_ER_models.csv`.
Best-model coefficients: `03_habitat_PA_best_coefs.csv`, `03_habitat_ER_best_coefs.csv`.
Moran's I: `03_habitat_moran.csv`.
