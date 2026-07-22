# Multi-season occupancy / persistence

- Sites: 21
- Seasons: Winter_2021-2022, Winter_2022-2023, Winter_2023-2024, Winter_2024-2025
- Best initial-psi model: **stratum2**

## Estimates: all sites, and Grassland-only vs Agri-only
- [all] persistence_from_z: 0.718 (0.545–0.895), n_sites=21
- [all] colonization_from_z: 0.572 (0.353–0.889), n_sites=21
- [all] extinction_from_z: 0.282 (0.105–0.455), n_sites=21
- [Grassland] persistence_from_z: 0.818 (0.64–0.974), n_sites=13
- [Grassland] colonization_from_z: 0.687 (0.3–1), n_sites=13
- [Grassland] extinction_from_z: 0.182 (0.026–0.36), n_sites=13
- [Agri] persistence_from_z: 0.388 (0–0.8), n_sites=8
- [Agri] colonization_from_z: 0.531 (0.312–0.9), n_sites=8
- [Agri] extinction_from_z: 0.612 (0.2–1), n_sites=8

## Posterior checks
- Maximum R-hat: 1.008; parameters > 1.1: 0
- Freeman-Tukey PPC Bayesian p-value (site-grouped, all seasons): 0.435
- Chi-squared PPC Bayesian p-value (site-grouped, all seasons): 0.409
- Freeman-Tukey by winter: Winter_2021-2022=0.425; Winter_2022-2023=0.135; Winter_2023-2024=0.503; Winter_2024-2025=0.676
- Chi-squared by winter: Winter_2021-2022=0.284; Winter_2022-2023=0.083; Winter_2023-2024=0.628; Winter_2024-2025=0.642

PPC: `04_persistence_ppc.csv`; R-hat: `04_persistence_rhat.csv`.
