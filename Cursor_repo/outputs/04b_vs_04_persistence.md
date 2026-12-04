# 04b unmarked::colext vs 04 spOccupancy::tPGOcc

- Sites: 21 (same filter as 04; year-only Agri dropped)
- Seasons: Winter_2021-2022, Winter_2022-2023, Winter_2023-2024, Winter_2024-2025
- 04b best (AIC): **null**; 04 best (WAIC): **stratum2**

## Model selection

| Model | 04b AIC (Δ) | 04 WAIC (Δ) |
|---|---:|---:|
| null | 355 (0) | 357.23 (2.54) |
| stratum2 | 356.32 (1.33) | 354.69 (0) |

## Initial occupancy

04b AIC-best is shown for `all` (null). Stratum rows use each package's stratum2 fit
(04 selected stratum2 by WAIC; 04b keeps null as selected but stratum2 is within ΔAIC 2).

| Stratum | 04b colext | 04 tPGOcc |
|---|---|---|
| all (null model) | 0.649 (0.332–0.873) | 0.672 (0.467–0.902) |
| Agri (stratum2 model) | 0.466 (0.101–0.872) | 0.498 (0.255–0.797) |
| Grassland (stratum2 model) | 0.73 (0.315–0.941) | 0.782 (0.557–0.973) |

## Pooled turnover (shared parameters)

04b: MLE `colext` epsilon/gamma (persistence = 1 − extinction).
04: posterior rates derived from latent `z` (pooled over intervals).

| Quantity | 04b colext | 04 tPGOcc (all sites, from z) |
|---|---|---|
| persistence | 0.864 (0.447–0.98) | 0.717 (0.545–0.896) |
| colonization | 0.206 (0.045–0.588) | 0.572 (0.364–0.875) |
| extinction | 0.136 (0.02–0.553) | 0.283 (0.104–0.455) |
| detection | 0.131 (0.092–0.182) | (not reported as single p) |

## Year-wise occupancy (all sites)

04b smoothed ≈ finite-sample occupancy; 04 `occupancy_from_z` is the Bayesian analogue.

| Season | 04b smoothed | 04 occupancy_from_z |
|---|---|---|
| Winter_2021-2022 | 0.649 | 0.697 (0.524–0.905) |
| Winter_2022-2023 | 0.603 | 0.636 (0.429–0.857) |
| Winter_2023-2024 | 0.604 | 0.642 (0.429–0.858) |
| Winter_2024-2025 | 0.633 | 0.721 (0.524–0.952) |

## Year-wise occupancy by stratum (projected)

04b: recursive ψ_t from stratum2 initial ψ + that model's shared φ/γ (point only).
04: mean latent z by stratum (posterior mean, 95% CrI).

| Group | Season | 04b projected | 04 occupancy_from_z |
|---|---|---|---|
| Grassland | Winter_2021-2022 | 0.73 | 0.817 (0.615–1) |
| Grassland | Winter_2022-2023 | 0.678 | 0.747 (0.462–1) |
| Grassland | Winter_2023-2024 | 0.646 | 0.812 (0.615–1) |
| Grassland | Winter_2024-2025 | 0.627 | 0.792 (0.538–1) |
| Agri | Winter_2021-2022 | 0.466 | 0.503 (0.25–0.875) |
| Agri | Winter_2022-2023 | 0.52 | 0.455 (0.25–0.875) |
| Agri | Winter_2023-2024 | 0.552 | 0.367 (0.125–0.75) |
| Agri | Winter_2024-2025 | 0.571 | 0.606 (0.375–0.875) |

## Notes

- Same 21 sites and y array construction as `04_persistence.R`.
- 04b reports parametric MLE persistence/colonisation; 04 reports z-derived rates
  (this spOccupancy build does not return phi/gamma/epsilon).
- Stratum-specific turnover in 04 is a post-hoc split of shared-parameter z;
  04b keeps gamma/epsilon shared (no stratum on turnover).

Outputs: `04b_colext_model_compare.csv`, `04b_colext_initial_psi.csv`,
`04b_colext_estimates.csv`, `04b_colext_occupancy_yearwise.csv`.
