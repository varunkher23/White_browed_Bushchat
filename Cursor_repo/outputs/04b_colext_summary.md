# Dynamic occupancy — unmarked::colext (04b)

- Sites: 21
- Seasons: Winter_2021-2022, Winter_2022-2023, Winter_2023-2024, Winter_2024-2025
- Best initial-occupancy model (AIC): **null**

## Model comparison (AIC)

| Model | Initial occupancy | AIC | delta AIC | Selected |
|---|---|---:|---:|---|
| null | psi~1; shared turnover | 355 | 0 | yes |
| stratum2 | psi~stratum2; shared turnover | 356.32 | 1.33 | no |

## Shared turnover + detection (psi-only best model)

- persistence: 0.864 (0.447–0.98)
- colonization: 0.206 (0.045–0.588)
- extinction: 0.136 (0.02–0.553)
- detection: 0.131 (0.092–0.182)

## Turnover model comparison (AIC)

Best among psi~stratum2 ± stratum turnover: **both_stratum**

| Model | Formula | AIC | delta AIC |
|---|---|---:|---:|
| both_stratum | psi~stratum2; gamma~stratum2; epsilon~stratum2 | 350.18 | 0 |
| eps_stratum | psi~stratum2; epsilon~stratum2; gamma~1 | 352.12 | 1.94 |
| null | psi~1; shared turnover | 355 | 4.82 |
| stratum2 | psi~stratum2; shared turnover | 356.32 | 6.14 |
| gam_stratum | psi~stratum2; gamma~stratum2; epsilon~1 | 356.8 | 6.62 |

## Stratum-specific persistence (best turnover: both_stratum)

- **Agri** persistence: 0 (0–1); colonization: 0.541 (0.189–0.857); extinction: 1 (0–1)
- **Grassland** persistence: 0.925 (0.522–0.993); colonization: 0.081 (0.005–0.623); extinction: 0.075 (0.007–0.478)

Table: `04b_colext_persistence_by_stratum.csv`.
