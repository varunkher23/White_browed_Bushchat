# Supplementary Material C
## Habitat association and vegetation structure

Paste into Word with Heading 1 / 2 / 3 as for Density SI (Supplementary Material A).
Sources: `03_habitat_association.R`, `03b_vegetation_pca.R`; tables from `Cursor_repo/outputs/`.

---

## C1. Overview

This supplementary material supports the habitat-association and vegetation-structure analyses of White-browed Bushchat (*Saxicola macrorhynchus*) in the Desert National Park (DNP), Rajasthan, India. It covers (i) **land-cover association** of segment-level presence/absence (PA) and encounter rate (ER) across four winters, using competing habitat-strata hypotheses, and (ii) **vegetation-structure drivers** in Winter 2023–2024, when plot-level vegetation was surveyed. Grassland-versus-agriculture encounter-rate comparison for density estimation is reported in Supplementary Material A and is not repeated here. Analyses were conducted in R with packages **lme4** and base GLM (scripts: `03_habitat_association.R`, `03b_vegetation_pca.R`; outputs in `Cursor_repo/outputs/`).

**Study design summary**

| Item | Value |
|------|-------|
| Species | White-browed Bushchat (*Saxicola macrorhynchus*) |
| Habitat association seasons | Winter 2021–22, 2022–23, 2023–24, 2024–25 |
| Habitat association data | Segment × year rows (n = 304); 95 unique segments |
| WBB-positive rows / individuals | 49 / 77 |
| Vegetation season | Winter 2023–2024 only |
| Vegetation data | Segments with bird effort and habitat-form vegetation (n = 66; 8 WBB-positive) |
| Responses | PA (detection of ≥1 individual) and ER (count with log-effort offset) |

**Land-cover codes (`landcover3`)**

| Code | Meaning |
|------|---------|
| RG | Restored grasslands (reference level) |
| PG | Protected / old-growth grasslands |
| RL | Rangelands |
| CL | Croplands |

**Protection / grazing codes (`stratum_prot`)**

| Code | Meaning |
|------|---------|
| OG | Open (grazed) grassland (reference) |
| PG | Protected / ungrazed grassland |
| AG | Agriculture |

**Coarse habitat (`stratum2`)**

| Code | Meaning |
|------|---------|
| Grassland | Grassland sites (reference for habitat GLMMs) |
| Agri | Agricultural mosaic |

---

## C2. Habitat-strata association (pooled winters)

### C2.1 Methods

Segment × year rows from the effort table were analysed with generalized linear mixed models (GLMMs) with a random intercept for survey year `(1 | year)`. Two responses were modelled:

1. **Presence/absence (PA)** — binomial GLMM, logit link  
2. **Encounter rate (ER)** — Poisson GLMM, log link, offset `log(effort_km)`

Four competing fixed-effect hypotheses were fitted for each response:

| Model | Hypothesis | Formula (PA; ER adds offset) |
|-------|------------|------------------------------|
| null | No stratum effect | ~ 1 + (1 \| year) |
| stratum2 | Agri vs Grassland | ~ stratum2 + (1 \| year) |
| stratum_prot | AG vs PG vs OG | ~ stratum_prot + (1 \| year) |
| landcover3 | CL / PG / RG / RL | ~ landcover3 + (1 \| year) |

Reference levels: `stratum2` = Grassland; `stratum_prot` = OG; `landcover3` = RG. Vegetation structure was **not** in this competing set (descriptive / exploratory support only; see C3). Models were ranked by AICc; when ΔAICc ≤ 2 the simpler model (fewer stratum terms) was preferred. Year random-effect SDs were singular (~0) for all candidates, indicating little among-year variance in PA/ER after the fixed stratum terms.

Spatial autocorrelation was assessed with Moran’s I (k = 4 nearest neighbours on segment centroids) on (i) mean PA across years and (ii) segment-mean Pearson residuals from the selected PA model.

**Sample sizes (segment × year rows)**

| Classification | Counts |
|----------------|--------|
| stratum2 | Grassland = 174, Agri = 130 |
| stratum_prot | OG = 137, PG = 37, AG = 130 |
| landcover3 | RG = 93, PG = 37, RL = 44, CL = 130 |
| PA positives by stratum2 | Grassland = 35, Agri = 14 |

### C2.2 Results — model comparison

For both PA and ER, **landcover3** was selected with strong AICc support over coarser stratum hypotheses (all ΔAICc > 14).

**Table C1.** Presence/absence GLMM comparison (AICc). Selected model prefers fewer stratum terms when ΔAICc ≤ 2.

| Model | Hypothesis | AICc | ΔAICc | Selected | Converged |
|-------|------------|-----:|------:|:--------:|:---------:|
| landcover3 | CL / PG / RG / RL | 255.17 | 0 | yes | yes |
| stratum2 | Agri vs Grassland | 269.61 | 14.44 | no | yes |
| stratum_prot | AG vs PG vs OG | 271.20 | 16.03 | no | yes |
| null | No stratum effect | 272.55 | 17.38 | no | yes |

**Table C2.** Encounter-rate Poisson GLMM comparison (AICc; offset = log effort).

| Model | Hypothesis | AICc | ΔAICc | Selected | Converged |
|-------|------------|-----:|------:|:--------:|:---------:|
| landcover3 | CL / PG / RG / RL | 365.48 | 0 | yes | yes |
| stratum2 | Agri vs Grassland | 386.44 | 20.96 | no | yes |
| stratum_prot | AG vs PG vs OG | 387.51 | 22.02 | no | yes |
| null | No stratum effect | 397.07 | 31.59 | no | yes |

### C2.3 Results — best-model coefficients (`landcover3`)

Coefficients are relative to restored grasslands (RG). Odds ratios (PA) and rate ratios (ER) are exp(β).

**Table C3.** Best PA model (`landcover3`): logit coefficients and odds ratios vs RG.

| Term | Estimate | SE | z | P | OR (95% CI) |
|------|---------:|---:|--:|--:|------------:|
| Intercept (RG) | −0.842 | 0.226 | −3.73 | <0.001 | — |
| PG | −0.800 | 0.500 | −1.60 | 0.110 | 0.45 (0.17–1.20) |
| RL | −2.919 | 1.037 | −2.82 | 0.005 | 0.05 (0.01–0.41) |
| CL | −1.272 | 0.362 | −3.51 | <0.001 | 0.28 (0.14–0.57) |

Year RE SD ≈ 0.

**Table C4.** Best ER model (`landcover3`): log rate coefficients and rate ratios vs RG.

| Term | Estimate | SE | z | P | RR (95% CI) |
|------|---------:|---:|--:|--:|------------:|
| Intercept (RG) | −0.790 | 0.141 | −5.59 | <0.001 | — |
| PG | −0.669 | 0.362 | −1.85 | 0.065 | 0.51 (0.25–1.04) |
| RL | −2.392 | 0.721 | −3.32 | <0.001 | 0.09 (0.02–0.38) |
| CL | −1.306 | 0.287 | −4.55 | <0.001 | 0.27 (0.15–0.48) |

Year RE SD ≈ 0.

Relative to restored grasslands, croplands and rangelands showed substantially lower PA odds and encounter rates. Protected / old-growth grasslands were intermediate and not distinguishable from RG at α = 0.05 (wide intervals overlapping 1).

### C2.4 Spatial autocorrelation

**Table C5.** Moran’s I (k = 4) for habitat association.

| Quantity | Observed I | Expected I | n segments |
|----------|-----------:|-----------:|-----------:|
| Mean PA across years | 0.197 | −0.011 | 95 |
| PA residuals (landcover3) | 0.134 | −0.011 | 95 |

Residual spatial structure remained after landcover3, so stratum contrasts should be interpreted with that caveat.

**Figure note.** Companion figures: `03_habitat_PA_model_compare.png`, `03_habitat_ER_model_compare.png`.

---

## C3. Vegetation structure (Winter 2023–2024)

### C3.1 Methods

For Winter 2023–2024, segment-level PA and ER were joined to vegetation summaries from the habitat form and vegetation branches (trees, shrubs, understory). Six vegetation variables were used:

| Variable | Definition |
|----------|------------|
| `tree_foliar_vol` | Summed tree foliar volume |
| `tree_density` | Summed tree stem count |
| `shrub_volume` | Summed shrub volume (scaled) |
| `shrub_density` | Summed shrub count |
| `understory_volume` | Height-class midpoint × percent-cover, summed across height classes |
| `grass_cover_frac` | Grass cover among vegetated quadrats (excludes ‘None’ / bare ground) |

Collinearity was screened with pairwise correlations and VIFs. With 2 pairs at |r| > 0.6 and max VIF = 8.89, predictors were reduced by PCA (centred and scaled). Competing GLMs were capped at ≤2 predictor terms and ranked by AICc with the same parsimony rule (ΔAICc ≤ 2 → fewer terms). Given only ~8 WBB-positive segments, vegetation models are treated as **exploratory / hypothesis-generating**.

Candidate sets (after PCA trigger):

| Model | Formula |
|-------|---------|
| null | ~ 1 |
| PC1 | ~ PC1 |
| PC1_PC2 | ~ PC1 + PC2 |
| grass_cover_frac | ~ grass_cover_frac |

PA used binomial GLMs; ER used Poisson GLMs with offset `log(effort_km)`. Moran’s I (k = 4) was computed on raw PA and Pearson residuals of the selected PA model.

### C3.2 PCA

**Table C6.** PCA loadings and variance explained (variables centred and scaled).

| Variable | PC1 | PC2 | PC3 |
|----------|----:|----:|----:|
| tree_foliar_vol | 0.399 | 0.514 | −0.277 |
| tree_density | 0.407 | 0.529 | −0.191 |
| shrub_volume | −0.582 | 0.320 | −0.206 |
| shrub_density | −0.573 | 0.329 | −0.250 |
| understory_volume | 0.078 | −0.441 | −0.521 |
| grass_cover_frac | 0.048 | −0.227 | −0.714 |
| **Variance explained** | **36.3%** | **27.1%** | **21.1%** |

PC1 mainly contrasts tree structure (positive loadings) with shrub structure (negative loadings). PC2 loads positively on trees/shrubs and negatively on understory/grass cover.

**High correlations (|r| > 0.6):** tree_foliar_vol–tree_density (r = 0.74); shrub_volume–shrub_density (r = 0.94).

### C3.3 Results — model comparison

**Table C7.** Vegetation PA GLM comparison (AICc).

| Model | AICc | ΔAICc | Selected | Converged |
|-------|-----:|------:|:--------:|:---------:|
| PC1 | 48.14 | 0 | yes | yes |
| PC1_PC2 | 49.41 | 1.27 | no | yes |
| grass_cover_frac | 50.33 | 2.20 | no | yes |
| null | 50.81 | 2.68 | no | yes |

**Table C8.** Vegetation ER GLM comparison (AICc). Parsimony selected **null** (ΔAICc ≤ 2 of the lowest AICc).

| Model | AICc | ΔAICc | Selected | Converged |
|-------|-----:|------:|:--------:|:---------:|
| grass_cover_frac | 61.23 | 0 | no | yes |
| PC1 | 62.34 | 1.11 | no | yes |
| null | 63.13 | 1.89 | yes | yes |
| PC1_PC2 | 63.25 | 2.01 | no | yes |

### C3.4 Best-model coefficients

**Table C9.** Best PA model (PC1).

| Term | Estimate | SE | P | OR per PC1 unit (95% CI) |
|------|---------:|---:|--:|-------------------------:|
| Intercept | −2.186 | 0.433 | <0.001 | — |
| PC1 | −0.510 | 0.234 | 0.029 | 0.60 (0.38–0.95) |

A one-unit increase in PC1 (more tree-dominated / less shrub-dominated structure) was associated with lower odds of WBB presence.

**Table C10.** Best ER model (null).

| Term | Estimate | SE | P |
|------|---------:|---:|--:|
| Intercept | −1.847 | 0.316 | <0.001 |

No vegetation predictor improved ER enough under the AICc + parsimony rule.

### C3.5 Spatial autocorrelation

**Table C11.** Moran’s I (k = 4) for vegetation PA.

| Quantity | Observed I | Expected I | n segments |
|----------|-----------:|-----------:|-----------:|
| PA (raw) | −0.015 | −0.015 | 66 |
| PA residuals (PC1) | 0.013 | −0.015 | 66 |

Little evidence of residual spatial autocorrelation at this scale for the 2023–24 vegetation subset.

**Figure note.** Companion figures: `03b_vegetation_PA_model_compare.png`, `03b_vegetation_pca_loadings.png`.

---

## C4. Interpretation notes

1. Habitat association answers a different question from Density SI stratum2 ER: here coarser and finer land-cover partitions compete, and **four-level land cover** outperforms Grassland–Agri and protection strata for both PA and ER.
2. Restored grasslands (RG) were the land-cover reference with the highest relative use; croplands and rangelands were consistently lower. Protected / old-growth grasslands overlapped RG.
3. Vegetation models are based on one winter and few positive segments (n⁺ = 8) — treat PC1 support for PA as exploratory. ER preferred the null after parsimony.
4. Year RE SDs near zero in habitat GLMMs imply that after land-cover terms, among-winter variance in these responses is small; residual Moran’s I on PA still warrants caution about spatial non-independence.

---

## C5. File index

| File | Content |
|------|---------|
| `03_habitat_PA_models.csv` | PA GLMM AICc table |
| `03_habitat_ER_models.csv` | ER GLMM AICc table |
| `03_habitat_PA_best_coefs.csv` | Best PA (`landcover3`) coefficients |
| `03_habitat_ER_best_coefs.csv` | Best ER (`landcover3`) coefficients |
| `03_habitat_moran.csv` | Moran’s I (mean PA / residuals) |
| `03_habitat_summary.md` | Habitat narrative summary |
| `03b_vegetation_PA_models.csv` | Vegetation PA AICc table |
| `03b_vegetation_ER_models.csv` | Vegetation ER AICc table |
| `03b_vegetation_PA_best_coefs.csv` | Best PA (PC1) coefficients |
| `03b_vegetation_ER_best_coefs.csv` | Best ER (null) coefficients |
| `03b_vegetation_correlations.csv` | Vegetation correlation matrix |
| `03b_vegetation_pca_loadings.csv` | PCA loadings + variance |
| `03b_vegetation_moran.csv` | Moran’s I (vegetation PA) |
| `03b_vegetation_summary.md` | Vegetation narrative summary |
| `figures/03_habitat_*.png` | Habitat model-comparison figures |
| `figures/03b_vegetation_*.png` | Vegetation PCA / model figures |
