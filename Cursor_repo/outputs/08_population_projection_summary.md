# Population projection — landcover3 (model ER × shared ESW)

Encounter rates: marginal means from best habitat ER GLMM (`landcover3`), year RE = 0.
Detection: pooled null half-normal ESW from `02`. Density D = ER / (2 · ESW).
Suitable area after masks; priority PG > RG > CL > RL.

## Densities (birds / km²)

- RG: ER=0.454 → D=4.830 (3.469–6.726)
- PG: ER=0.232 → D=2.473 (1.278–4.785)
- RL: ER=0.041 → D=0.442 (0.126–1.553)
- CL: ER=0.123 → D=1.308 (0.782–2.189)

## Sampled blocks

- PG: 15.44 km² → N=38.2 (19.7–73.9)
- RG: 39.55 km² → N=191.0 (137.2–266.0)
- RL (other grassland): 34.75 km² → N=15.4 (4.4–54.0)
- CL (agri): 73.67 km² → N=96.4 (57.6–161.3)
- Unsuitable: 12.82 km²
- **N Total: 341.0 (218.9–555.2)**
- 500 m cells: 818

## Extrapolation blocks

- PG: 22.94 km² → N=56.7 (29.3–109.8)
- RG: 58.12 km² → N=280.7 (201.6–390.9)
- RL (other grassland): 234.82 km² → N=103.7 (29.5–364.6)
- CL (agri): 289.33 km² → N=378.6 (226.2–633.5)
- Unsuitable: 130.17 km²
- **N Total: 819.8 (486.7–1498.8)**
- 500 m cells: 3151

## Outputs

- `08_landcover3_densities.csv`
- `08_population_projection_habitat_area_*.csv`
- `08_population_projection_totals_*.csv`
- `08_population_projection_500m_*.gpkg` / `.csv`
