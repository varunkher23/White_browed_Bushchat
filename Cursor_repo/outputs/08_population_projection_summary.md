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

- PG: 15.43 km² → N=38.2 (19.7–73.8)
- RG: 39.47 km² → N=190.6 (136.9–265.5)
- RL (other grassland): 34.8 km² → N=15.4 (4.4–54.0)
- CL (agri): 73.56 km² → N=96.2 (57.5–161.1)
- Unsuitable: 12.98 km²
- **N Total: 340.4 (218.5–554.4)**
- 500 m cells: 818

## Extrapolation blocks

- PG: 22.92 km² → N=56.7 (29.3–109.7)
- RG: 57.48 km² → N=277.6 (199.4–386.6)
- RL (other grassland): 200.1 km² → N=88.4 (25.1–310.7)
- CL (agri): 225.09 km² → N=294.5 (176.0–492.8)
- Unsuitable: 90.38 km²
- **N Total: 717.2 (429.8–1299.8)**
- 500 m cells: 2606

## Outputs

- `08_landcover3_densities.csv`
- `08_population_projection_habitat_area_*.csv`
- `08_population_projection_totals_*.csv`
- `08_population_projection_500m_*.gpkg` / `.csv`
