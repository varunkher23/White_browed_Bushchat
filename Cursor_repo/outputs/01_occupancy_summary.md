# Occupancy year-wise + pooled

Competing set: **null vs stratum2** (Grassland vs Agri). Headline result below is
psi_Grassland vs psi_Agri from the stratum2 fit, reported for every winter + pooled
regardless of which model wins WAIC that season; the null/stratum2 WAIC comparison
is kept for transparency in `01_occ_model_compare_*.csv`.

## Winter_2021-2022
- WAIC-best model: **null** (WAIC=130.83)
- Freeman-Tukey PPC Bayesian p-value (site-grouped): 0.381
- Maximum R-hat: 1.012; parameters > 1.1: 0
- psi_Grassland: 0.811 (0.489–0.991), n_sites=10
- psi_Agri: 0.636 (0.240–0.959), n_sites=6

- Moran I (WAIC-best psi): 0 (p=NA)

## Winter_2022-2023
- WAIC-best model: **null** (WAIC=85.43)
- Freeman-Tukey PPC Bayesian p-value (site-grouped): 0.461
- Maximum R-hat: 1.008; parameters > 1.1: 0
- psi_Grassland: 0.490 (0.189–0.897), n_sites=13
- psi_Agri: 0.382 (0.114–0.785), n_sites=8

- Moran I (WAIC-best psi): 0 (p=NA)

## Winter_2023-2024
- WAIC-best model: **null** (WAIC=105.83)
- Freeman-Tukey PPC Bayesian p-value (site-grouped): 0.4
- Maximum R-hat: 1.028; parameters > 1.1: 0
- psi_Grassland: 0.760 (0.396–0.989), n_sites=13
- psi_Agri: 0.534 (0.188–0.937), n_sites=12

- Moran I (WAIC-best psi): 0 (p=NA)

## Winter_2024-2025
- WAIC-best model: **null** (WAIC=68.07)
- Freeman-Tukey PPC Bayesian p-value (site-grouped): 0.598
- Maximum R-hat: 1.006; parameters > 1.1: 0
- psi_Grassland: 0.762 (0.343–0.995), n_sites=12
- psi_Agri: 0.704 (0.288–0.974), n_sites=7

- Moran I (WAIC-best psi): 0 (p=NA)

## pooled
- WAIC-best model: **null** (WAIC=355.85)
- Freeman-Tukey PPC Bayesian p-value (site-grouped): 0.077
- Maximum R-hat: 1.001; parameters > 1.1: 0
- psi_Grassland: 0.751 (0.483–0.956), n_sites=13
- psi_Agri: 0.734 (0.449–0.943), n_sites=8

Pooled is a robustness reference, not a replacement for year-wise results.
