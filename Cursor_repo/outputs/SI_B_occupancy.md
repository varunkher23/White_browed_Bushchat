# Supplementary Material B
## Occupancy estimation (single-season and multi-season)

Paste into Word with Heading 1 / 2 / 3 as for Density SI (Supplementary Material A).
Sources: `01_occupancy_yearwise.R`, `04_persistence.R`; tables from `Cursor_repo/outputs/`.

---

## B1. Overview

This supplementary material supports the occupancy analyses of White-browed Bushchat (*Saxicola macrorhynchus*) in the Desert National Park (DNP), Rajasthan, India. It covers (i) **single-season occupancy** fitted separately for each winter and once on winters pooled, as a year-wise check on grassland versus agriculture, and (ii) **multi-season (dynamic) occupancy**, from which year-wise occupancy and between-winter persistence, colonisation, and extinction are derived. Surveys used 500 m line-transect segments as spatial replicates within 1 km² analysis sites. Analyses were conducted in R with package **unmarked** (scripts: `01_occupancy_yearwise.R`, `04_persistence.R`; outputs in `Cursor_repo/outputs/`).

**Study design summary**

| Item | Value |
|------|-------|
| Species | White-browed Bushchat (*Saxicola macrorhynchus*) |
| Seasons (primary periods) | Winter 2021–22, 2022–23, 2023–24, 2024–25 |
| Spatial unit | Analysis site (parent grid or Mix assemblage) |
| Secondary replicates | Transect visits within a winter |
| Strata | Grassland vs Agri (`stratum2`) |
| Single-season sites | Whoever was surveyed that winter (incl. year-only Agri grids in 2023–24) |
| Dynamic-occupancy sites | 21 primary-design sites (13 Grassland, 8 Agri); year-only sites excluded |

---

## B2. Single-season occupancy

### B2.1 Methods

For each winter, and once for all winters pooled, we fitted single-season occupancy models (`unmarked::occu`) to site × visit detection/non-detection data. Detection was intercept-only (`p ~ 1`). Two occupancy models were compared: a null model (`ψ ~ 1`) and a habitat model allowing grassland and agriculture to differ (`ψ ~ stratum2`). Models were ranked by AIC; when ΔAIC ≤ 2 we preferred the simpler (null) model.

Regardless of which model won AIC, **headline grassland vs agriculture occupancy** was always taken from the stratum2 fit, so the habitat contrast is reported consistently across winters. Uncertainty for that contrast used asymptotic draws from a multivariate normal approximation to the state-parameter estimates and variance–covariance matrix (2,000 draws). Pooled analyses stacked visits across winters within sites and are treated as a robustness check, not a substitute for year-wise results.

### B2.2 Results

In every winter and in the pooled analysis, the **null** model was selected (stratum2 always within ΔAIC ≤ 2 of null, except that support for habitat was weak). Point estimates of ψ were generally higher in grassland than agriculture in 2021–22 to 2023–24; intervals were wide, and 2024–25 estimates were poorly constrained.

**Table B1.** Single-season model comparison (AIC). Selected model prefers null when ΔAIC ≤ 2.

| Season | Model | AIC | ΔAIC | Selected | n sites |
|--------|-------|----:|-----:|:--------:|--------:|
| 2021–22 | null | 130.74 | 0 | yes | 16 |
| 2021–22 | stratum2 | 131.60 | 0.86 | no | 16 |
| 2022–23 | null | 85.41 | 0 | yes | 21 |
| 2022–23 | stratum2 | 86.89 | 1.48 | no | 21 |
| 2023–24 | null | 105.82 | 0.00 | yes | 25 |
| 2023–24 | stratum2 | 105.82 | 0 | no | 25 |
| 2024–25 | null | 69.33 | 0 | yes | 19 |
| 2024–25 | stratum2 | 71.33 | 2.00 | no | 19 |
| pooled | null | 381.06 | 0 | yes | 25 |
| pooled | stratum2 | 382.90 | 1.85 | no | 25 |

**Table B2.** Occupancy probability (ψ) from the stratum2 fit (mean and 95% CI), and asymptotic P(ψ_Grassland > ψ_Agri).

| Season | ψ Grassland (95% CI) | n | ψ Agri (95% CI) | n | P(G > A) |
|--------|---------------------:|--:|----------------:|--:|---------:|
| 2021–22 | 0.864 (0.207–0.994) | 10 | 0.507 (0.099–0.906) | 6 | 0.82 |
| 2022–23 | 0.466 (0.186–0.769) | 13 | 0.288 (0.068–0.691) | 8 | 0.76 |
| 2023–24 | 0.829 (0.092–0.996) | 13 | 0.402 (0.101–0.801) | 12 | 0.85 |
| 2024–25 | 0.846 (0.008–1.000) | 12 | 0.858 (0.002–1.000) | 7 | 0.48 |
| pooled | 0.736 (0.413–0.917) | 13 | 0.812 (0.423–0.962) | 12 | 0.33 |

**Figure note.** Companion figures: `01_occupancy_grassland_agri.png` (ψ ± CI by winter), `01_occupancy_posterior_violin.png`, `01_occupancy_posterior_contrast.png`.

---

## B3. Multi-season (dynamic) occupancy

### B3.1 Methods

We modelled occupancy across the four winters with a MacKenzie dynamic occupancy model (`unmarked::colext`). Primary periods were winters; secondary periods were replicate visits within a winter. Only the 21 primary-design sites were included (13 grassland, 8 agriculture). Detection histories were a site × (winter × visit) matrix with missing visits coded NA.

Three models were fitted, all with intercept-only detection (`p ~ 1`):

1. **shared_null** — `ψ ~ 1`, `γ ~ 1`, `ε ~ 1`
2. **shared_stratum** — `ψ ~ stratum2`; colonisation and extinction shared
3. **stratum_turnover** — `ψ`, `γ`, and `ε ~ stratum2`

Models were ranked by AIC. **All reported dynamic estimates** (initial occupancy, turnover, detection, and year-wise smoothed occupancy) come from the single AIC-best model. Persistence was \(1 - \varepsilon\). Year-wise finite-sample occupancy used the model’s site-level smoothed occupancy trajectory, averaged overall and within each stratum; 95% CIs used nonparametric bootstrap SEs (`nonparboot`, \(B = 200\)) with a normal approximation on the probability scale, truncated to [0, 1].

### B3.2 Results

The AIC-best model was **stratum_turnover** (AIC = 350.18). Shared-turnover models were not competitive (null ΔAIC = 4.82; shared_stratum ΔAIC = 6.14).

**Table B3.** Dynamic occupancy model comparison (AIC).

| Model | Formula summary | AIC | ΔAIC | Selected |
|-------|-----------------|----:|-----:|:--------:|
| stratum_turnover | ψ, γ, ε ~ stratum2; p ~ 1 | 350.18 | 0 | yes |
| shared_null | ψ, γ, ε, p ~ 1 | 355.00 | 4.82 | no |
| shared_stratum | ψ ~ stratum2; γ, ε, p ~ 1 | 356.32 | 6.14 | no |

**Detection.** Per-visit detection was low: \(p = 0.146\) (95% CI 0.108–0.195).

**Initial occupancy (first winter).** Grassland ψ = 0.687 (0.322–0.910); Agri ψ = 0.475 (0.124–0.853).

**Table B4.** Year-wise smoothed occupancy from the AIC-best dynamic model (bootstrap 95% CI).

| Winter | All (n=21) | Grassland (n=13) | Agri (n=8) |
|--------|-----------:|-----------------:|-----------:|
| 2021–22 | 0.606 (0.337–0.876) | 0.687 (0.387–0.987) | 0.475 (0.173–0.777) |
| 2022–23 | 0.511 (0.280–0.742) | 0.627 (0.368–0.886) | 0.323 (0.011–0.636) |
| 2023–24 | 0.487 (0.235–0.739) | 0.642 (0.364–0.920) | 0.236 (0.000–0.576) |
| 2024–25 | 0.580 (0.337–0.822) | 0.624 (0.357–0.892) | 0.507 (0.202–0.812) |

**Table B5.** Persistence, colonisation, and extinction from the AIC-best model (stratum_turnover).

| Stratum | n | Persistence (95% CI) | Colonisation (95% CI) | Extinction (95% CI) |
|---------|--:|---------------------:|----------------------:|--------------------:|
| Grassland | 13 | 0.925 (0.522–0.993) | 0.081 (0.005–0.623) | 0.075 (0.007–0.478) |
| Agri | 8 | ≈0.000 (0–1) | 0.541 (0.189–0.857) | ≈1.000 (0–1) |

Grassland sites showed high persistence and low extinction. Agriculture extinction sat near the probability boundary, with confidence intervals spanning nearly 0–1; agriculture persistence/extinction from this model should be treated as unstable given small sample size (n = 8).

**Figure note.** Companion figure: `04_persistence_grassland_agri.png`.

---

## B4. Interpretation notes

1. Single-season and dynamic analyses answer related but different questions: year-wise `occu` allows a separate ψ each winter (and can include supplemental Agri grids); `colext` links winters with shared or stratum-specific turnover on a fixed 21-site panel.
2. AIC support for habitat on single-season ψ is weak (null preferred); the grassland–agri contrast is still reported from stratum2 for biological consistency with the main text.
3. Dynamic AIC strongly favours stratum-specific turnover, but Agri extinction is weakly identified—report Grassland dynamics with more confidence than Agri boundary estimates.

---

## B5. File index

| File | Content |
|------|---------|
| `01_occ_model_compare_all.csv` | Year-wise / pooled AIC table |
| `01_occ_psi_grassland_agri_all.csv` | Stratum2 ψ by season |
| `01_occ_psi_contrast_summary.csv` | ψ_G − ψ_A summary |
| `01_occupancy_summary.md` | Single-season narrative summary |
| `04_persistence_model_compare.csv` | Dynamic AIC table |
| `04_initial_psi_by_model.csv` | Initial ψ (best model) |
| `04_persistence_estimates.csv` | Persistence / colonisation / extinction |
| `04_occupancy_yearwise.csv` | Smoothed occupancy ± bootstrap CI (all / Grassland / Agri × year) |
| `04_persistence_summary.md` | Dynamic narrative summary |
| `figures/01_occupancy_*.png` | Single-season figures |
| `figures/04_persistence_grassland_agri.png` | Turnover figure |
