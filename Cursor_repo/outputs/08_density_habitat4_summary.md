# Density by grassland subtype (+ Agri)

- Common detection model (from 02): **null**
- ESW = 0.04697 km; CV(P_a) = 0.0946

Grassland segments classified by centroid intersection:
- **Old_growth** ← `protected_grassland.geojson`
- **Regenerating** ← `regenerating_agri.geojson` (if not Old_growth)
- **Other_grassland** ← remaining Grassland
- **Agri** unchanged

D = ER / (2 · ESW) with design-based Fewster R2 CIs; ER GLM null vs habitat4.

## Winter_2021-2022
- Best ER model: **habitat4**
- Regenerating: n=23, effort=55.69 km, ER=0.4130 /km, D=4.3968 /km2 (2.53–7.63)
- Other_grassland: n=0, effort=16.05 km, ER=0.0000 /km, D=0.0000 /km2 (0.00–2.45)
- Agri: n=2, effort=35.97 km, ER=0.0556 /km, D=0.5919 /km2 (0.18–2.00)

## Winter_2022-2023
- Best ER model: **habitat4**
- Old_growth: n=0, effort=8.01 km, ER=0.0000 /km, D=0.0000 /km2 (0.00–4.90)
- Regenerating: n=15, effort=29.47 km, ER=0.5090 /km, D=5.4182 /km2 (2.80–10.47)
- Other_grassland: n=0, effort=8.13 km, ER=0.0000 /km, D=0.0000 /km2 (0.00–4.83)
- Agri: n=5, effort=32.78 km, ER=0.1525 /km, D=1.6237 /km2 (0.62–4.22)

## Winter_2023-2024
- Best ER model: **null**
- Old_growth: n=0, effort=8.00 km, ER=0.0000 /km, D=0.0000 /km2 (0.00–4.91)
- Regenerating: n=9, effort=31.41 km, ER=0.2865 /km, D=3.0501 /km2 (1.58–5.89)
- Other_grassland: n=2, effort=8.01 km, ER=0.2497 /km, D=2.6579 /km2 (0.52–13.64)
- Agri: n=6, effort=43.01 km, ER=0.1395 /km, D=1.4850 /km2 (0.63–3.50)

## Winter_2024-2025
- Best ER model: **habitat4**
- Old_growth: n=0, effort=4.99 km, ER=0.0000 /km, D=0.0000 /km2 (0.00–7.88)
- Regenerating: n=12, effort=23.38 km, ER=0.5132 /km, D=5.4627 /km2 (2.52–11.83)
- Other_grassland: n=0, effort=4.00 km, ER=0.0000 /km, D=0.0000 /km2 (0.00–9.82)
- Agri: n=3, effort=18.42 km, ER=0.1629 /km, D=1.7341 /km2 (0.61–4.89)

## pooled
- Best ER model: **habitat4**
- Old_growth: n=0, effort=21.00 km, ER=0.0000 /km, D=0.0000 /km2 (0.00–1.87)
- Regenerating: n=59, effort=139.95 km, ER=0.4216 /km, D=4.4877 /km2 (2.94–6.84)
- Other_grassland: n=2, effort=36.19 km, ER=0.0553 /km, D=0.5883 /km2 (0.11–3.02)
- Agri: n=16, effort=130.18 km, ER=0.1229 /km, D=1.3084 /km2 (0.73–2.34)
