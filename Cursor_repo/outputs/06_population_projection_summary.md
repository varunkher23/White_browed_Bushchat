# Population projection (density × habitat area)

Unsuitable area removed using masks: irrigated_ag, rocky, settlement, undulating, water.
Remaining area stratified with `kharif_ag.tif` (1 = Agri, else Grassland).
Densities from AIC/parsimony-best null detection function (pooled ESW);
pooled densities drive the 500 m maps; year-wise densities are tabulated only.

## Pooled densities (birds / km²)

- Grassland: 3.294 (2.11–5.14)
- Agri: 1.308 (0.73–2.34)

## Sampled blocks

- Suitable Grassland: 81.84 km²
- Suitable Agri: 81.58 km²
- Unsuitable (masked): 12.82 km²
- N Grassland: 269.6 (172.7–420.7)
- N Agri: 106.7 (59.8–190.5)
- **N Total: 376.3 (232.5–611.3)**
- 500 m cells mapped: 818

## Extrapolation blocks

- Suitable Grassland: 301.49 km²
- Suitable Agri: 303.73 km²
- Unsuitable (masked): 130.17 km²
- N Grassland: 993.1 (636.3–1550.0)
- N Agri: 397.4 (222.7–709.3)
- **N Total: 1390.5 (858.9–2259.3)**
- 500 m cells mapped: 3151

## Outputs

- `06_population_projection_habitat_area_*.csv`
- `06_population_projection_totals_*.csv` (pooled + year-wise)
- `06_population_projection_500m_*.gpkg` / `.csv` (pooled densities)
