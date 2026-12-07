# Cursor_repo — WBB analysis scripts

Run from the project root (`Mihir_Jadhav/`):

```r
source("Cursor_repo/00_prepare_data.R")
source("Cursor_repo/01_occupancy_yearwise.R")
source("Cursor_repo/02_density_yearwise.R")
source("Cursor_repo/03_habitat_association.R")
source("Cursor_repo/03b_vegetation_pca.R")
source("Cursor_repo/04_persistence.R")
source("Cursor_repo/05_figures.R")
source("Cursor_repo/06_population_projection.R")
source("Cursor_repo/08_population_projection_landcover3.R")
source("Cursor_repo/07_population_maps.R")  # or: python Cursor_repo/07_population_maps.py
```

Occupancy (`01`, `04`) is **unmarked** only (`occu` / `colext`).
Population projection (`06`) multiplies stratum densities by mask-cleaned Agri/Grassland area in study blocks.
Finer projection (`08`) uses landcover3 GLMM encounter rates × shared ESW (PG/RG/RL/CL).
Map (`07`, Python) shows sampled vs extrapolation blocks with unsuitable masks.

Or with Rscript / Python:

```bash
Rscript Cursor_repo/00_prepare_data.R
Rscript Cursor_repo/01_occupancy_yearwise.R
# ...
Rscript Cursor_repo/05_figures.R
Rscript Cursor_repo/06_population_projection.R
Rscript Cursor_repo/08_population_projection_landcover3.R
python Cursor_repo/07_population_maps.py
```

Edit design lists and mix maps only in [`config.R`](config.R).
Compact GIS lives in [`GIS_Layers/`](GIS_Layers/) (regenerate with `python Cursor_repo/_pack_gis_layers.py`).

Outputs go to `outputs/`; figures to `outputs/figures/`; intermediates to `intermediates/`.
