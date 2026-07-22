# Occupancy year-wise + pooled

Competing set: **null vs stratum2** (Grassland vs Agri). Headline result below is
psi_Grassland vs psi_Agri from the stratum2 fit, reported for every winter + pooled
regardless of which model wins WAIC that season; the null/stratum2 WAIC comparison
is kept for transparency in `01_occ_model_compare_*.csv`.

## Winter_2021-2022
- WAIC-best model: **null** (WAIC=130.85)
- Freeman-Tukey PPC Bayesian p-value (site-grouped): 0.403
- Maximum R-hat: 1.007; parameters > 1.1: 0
- P(ψ_Grassland > ψ_Agri | data) = 0.835
- psi_Grassland: 0.810 (0.483–0.991), n_sites=10
- psi_Agri: 0.628 (0.238–0.952), n_sites=6

- Moran I (WAIC-best psi): 0 (p=NA)

## Winter_2022-2023
- WAIC-best model: **null** (WAIC=85.35)
- Freeman-Tukey PPC Bayesian p-value (site-grouped): 0.454
- Maximum R-hat: 1.01; parameters > 1.1: 0
- P(ψ_Grassland > ψ_Agri | data) = 0.707
- psi_Grassland: 0.501 (0.196–0.903), n_sites=13
- psi_Agri: 0.396 (0.119–0.801), n_sites=8

- Moran I (WAIC-best psi): 0 (p=NA)

## Winter_2023-2024
- WAIC-best model: **null** (WAIC=105.84)
- Freeman-Tukey PPC Bayesian p-value (site-grouped): 0.414
- Maximum R-hat: 1.011; parameters > 1.1: 0
- P(ψ_Grassland > ψ_Agri | data) = 0.884
- psi_Grassland: 0.761 (0.404–0.987), n_sites=13
- psi_Agri: 0.536 (0.183–0.937), n_sites=12

- Moran I (WAIC-best psi): 0 (p=NA)

## Winter_2024-2025
- WAIC-best model: **null** (WAIC=68.11)
- Freeman-Tukey PPC Bayesian p-value (site-grouped): 0.602
- Maximum R-hat: 1.003; parameters > 1.1: 0
- P(ψ_Grassland > ψ_Agri | data) = 0.638
- psi_Grassland: 0.763 (0.345–0.994), n_sites=12
- psi_Agri: 0.705 (0.289–0.973), n_sites=7

- Moran I (WAIC-best psi): 0 (p=NA)

## pooled
- WAIC-best model: **null** (WAIC=382.88)
- Freeman-Tukey PPC Bayesian p-value (site-grouped): 0.048
- Maximum R-hat: 1.002; parameters > 1.1: 0
- P(ψ_Grassland > ψ_Agri | data) = 0.473
- psi_Grassland: 0.755 (0.490–0.956), n_sites=13
- psi_Agri: 0.764 (0.495–0.942), n_sites=12

Pooled is a robustness reference, not a replacement for year-wise results.
