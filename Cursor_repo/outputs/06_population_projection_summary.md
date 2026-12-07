# Population projection (density × habitat area)

Unsuitable area removed using masks: irrigated_ag, rocky, settlement, undulating, water.
Remaining area stratified with `kharif_ag.tif` (1 = Agri, else Grassland).
Densities from AIC/parsimony-best null detection function (pooled ESW);
pooled densities drive the 500 m maps; year-wise densities are tabulated only.

## Pooled densities (birds / km²)

- Grassland: 3.294 (2.11–5.14)
- Agri: 1.308 (0.73–2.34)

## Sampled blocks

- Suitable Grassland: 81.91 km²
- Suitable Agri: 81.35 km²
- Unsuitable (masked): 12.98 km²
- N Grassland: 269.8 (172.9–421.1)
- N Agri: 106.4 (59.6–190.0)
- **N Total: 376.3 (232.5–611.1)**
- 500 m cells mapped: 818

## Extrapolation blocks

- Suitable Grassland: 266.29 km²
- Suitable Agri: 239.3 km²
- Unsuitable (masked): 90.38 km²
- N Grassland: 877.1 (562.0–1369.1)
- N Agri: 313.1 (175.4–558.8)
- **N Total: 1190.2 (737.4–1927.9)**
- 500 m cells mapped: 2606

## Outputs

- `06_population_projection_habitat_area_*.csv`
- `06_population_projection_totals_*.csv` (pooled + year-wise)
- `06_population_projection_500m_*.gpkg` / `.csv` (pooled densities)
