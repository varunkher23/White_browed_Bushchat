# Multi-season occupancy / persistence

- Sites: 21
- Seasons: Winter_2021-2022, Winter_2022-2023, Winter_2023-2024, Winter_2024-2025
- Best initial-occupancy model (WAIC): **stratum2**

## Model comparison (WAIC)

Competing models differ only in **initial occupancy** (`occ.formula`); detection is
intercept-only and turnover is shared (derived from latent `z`).

| Model | Initial occupancy | elpd | pD | WAIC | delta WAIC | Selected |
|---|---|---:|---:|---:|---:|---|
| stratum2 | Initial occupancy ~ stratum2 (Grassland vs Agri) | -174.37 | 2.97 | 354.69 | 0 | yes |
| null | Initial occupancy ~ 1 | -176.33 | 2.28 | 357.23 | 2.54 | no |

Selection rule: models with delta WAIC <= 2 are competitive; prefer the simpler model among competitive candidates (null < stratum2).

Full table: `04_persistence_model_compare.csv`.

### Initial occupancy by model (posterior mean, 95% CrI)

**null** (`Initial occupancy ~ 1`):
- all: 0.672 (0.467–0.902)

**stratum2** (`Initial occupancy ~ stratum2 (Grassland vs Agri)`):
- Agri: 0.498 (0.255–0.797)
- Grassland: 0.782 (0.557–0.973)

Initial psi by model: `04_initial_psi_by_model.csv`.

## Year-wise occupancy (latent z; denominator for persistence)
- [all] Winter_2021-2022 occupancy_from_z: 0.697 (0.524–0.905), n_sites=21
- [all] Winter_2022-2023 occupancy_from_z: 0.636 (0.429–0.857), n_sites=21
- [all] Winter_2023-2024 occupancy_from_z: 0.642 (0.429–0.858), n_sites=21
- [all] Winter_2024-2025 occupancy_from_z: 0.721 (0.524–0.952), n_sites=21
- [Grassland] Winter_2021-2022 occupancy_from_z: 0.817 (0.615–1), n_sites=13
- [Grassland] Winter_2022-2023 occupancy_from_z: 0.747 (0.462–1), n_sites=13
- [Grassland] Winter_2023-2024 occupancy_from_z: 0.812 (0.615–1), n_sites=13
- [Grassland] Winter_2024-2025 occupancy_from_z: 0.792 (0.538–1), n_sites=13
- [Agri] Winter_2021-2022 occupancy_from_z: 0.503 (0.25–0.875), n_sites=8
- [Agri] Winter_2022-2023 occupancy_from_z: 0.455 (0.25–0.875), n_sites=8
- [Agri] Winter_2023-2024 occupancy_from_z: 0.367 (0.125–0.75), n_sites=8
- [Agri] Winter_2024-2025 occupancy_from_z: 0.606 (0.375–0.875), n_sites=8

Year-wise occupancy: `04_occupancy_yearwise.csv`.

## Transitions by winter pair (occupancy at t → occupancy at t+1)
- [all] Winter_2021-2022 -> Winter_2022-2023 persistence_from_z: 0.667 (0.417–0.929), n_sites=21
- [all] Winter_2021-2022 -> Winter_2022-2023 colonization_from_z: 0.569 (0.25–1), n_sites=21
- [all] Winter_2021-2022 -> Winter_2022-2023 extinction_from_z: 0.333 (0.071–0.583), n_sites=21
- [all] Winter_2022-2023 -> Winter_2023-2024 persistence_from_z: 0.715 (0.5–0.933), n_sites=21
- [all] Winter_2022-2023 -> Winter_2023-2024 colonization_from_z: 0.515 (0.167–1), n_sites=21
- [all] Winter_2022-2023 -> Winter_2023-2024 extinction_from_z: 0.285 (0.067–0.5), n_sites=21
- [all] Winter_2023-2024 -> Winter_2024-2025 persistence_from_z: 0.786 (0.545–1), n_sites=21
- [all] Winter_2023-2024 -> Winter_2024-2025 colonization_from_z: 0.616 (0.286–1), n_sites=21
- [all] Winter_2023-2024 -> Winter_2024-2025 extinction_from_z: 0.214 (0–0.455), n_sites=21
- [Grassland] Winter_2021-2022 -> Winter_2022-2023 persistence_from_z: 0.778 (0.5–1), n_sites=13
- [Grassland] Winter_2021-2022 -> Winter_2022-2023 colonization_from_z: 0.618 (0–1), n_sites=13
- [Grassland] Winter_2021-2022 -> Winter_2022-2023 extinction_from_z: 0.222 (0–0.5), n_sites=13
- [Grassland] Winter_2022-2023 -> Winter_2023-2024 persistence_from_z: 0.855 (0.625–1), n_sites=13
- [Grassland] Winter_2022-2023 -> Winter_2023-2024 colonization_from_z: 0.708 (0–1), n_sites=13
- [Grassland] Winter_2022-2023 -> Winter_2023-2024 extinction_from_z: 0.145 (0–0.375), n_sites=13
- [Grassland] Winter_2023-2024 -> Winter_2024-2025 persistence_from_z: 0.838 (0.6–1), n_sites=13
- [Grassland] Winter_2023-2024 -> Winter_2024-2025 colonization_from_z: 0.618 (0–1), n_sites=13
- [Grassland] Winter_2023-2024 -> Winter_2024-2025 extinction_from_z: 0.162 (0–0.4), n_sites=13
- [Agri] Winter_2021-2022 -> Winter_2022-2023 persistence_from_z: 0.35 (0–1), n_sites=8
- [Agri] Winter_2021-2022 -> Winter_2022-2023 colonization_from_z: 0.549 (0.2–1), n_sites=8
- [Agri] Winter_2021-2022 -> Winter_2022-2023 extinction_from_z: 0.65 (0–1), n_sites=8
- [Agri] Winter_2022-2023 -> Winter_2023-2024 persistence_from_z: 0.319 (0–1), n_sites=8
- [Agri] Winter_2022-2023 -> Winter_2023-2024 colonization_from_z: 0.394 (0–1), n_sites=8
- [Agri] Winter_2022-2023 -> Winter_2023-2024 extinction_from_z: 0.681 (0–1), n_sites=8
- [Agri] Winter_2023-2024 -> Winter_2024-2025 persistence_from_z: 0.557 (0–1), n_sites=8
- [Agri] Winter_2023-2024 -> Winter_2024-2025 colonization_from_z: 0.621 (0.25–1), n_sites=8
- [Agri] Winter_2023-2024 -> Winter_2024-2025 extinction_from_z: 0.443 (0–1), n_sites=8

Interval-specific transitions: `04_persistence_by_interval.csv`.

## Pooled transitions: all sites, and Grassland-only vs Agri-only
- [all] persistence_from_z: 0.717 (0.545–0.896), n_sites=21
- [all] colonization_from_z: 0.572 (0.364–0.875), n_sites=21
- [all] extinction_from_z: 0.283 (0.104–0.455), n_sites=21
- [Grassland] persistence_from_z: 0.818 (0.652–1), n_sites=13
- [Grassland] colonization_from_z: 0.683 (0.308–1), n_sites=13
- [Grassland] extinction_from_z: 0.182 (0–0.348), n_sites=13
- [Agri] persistence_from_z: 0.389 (0–0.789), n_sites=8
- [Agri] colonization_from_z: 0.532 (0.312–0.889), n_sites=8
- [Agri] extinction_from_z: 0.611 (0.211–1), n_sites=8

## Posterior checks
- Maximum R-hat: 1.016; parameters > 1.1: 0
- Freeman-Tukey PPC Bayesian p-value (site-grouped, all seasons): 0.431
- Chi-squared PPC Bayesian p-value (site-grouped, all seasons): 0.404
- Freeman-Tukey by winter: Winter_2021-2022=0.425; Winter_2022-2023=0.132; Winter_2023-2024=0.49; Winter_2024-2025=0.676

PPC: `04_persistence_ppc.csv`; R-hat: `04_persistence_rhat.csv`.
