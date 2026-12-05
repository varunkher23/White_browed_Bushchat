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
```

Occupancy (`01`, `04`) is **unmarked** only (`occu` / `colext`).

Or with Rscript:

```bash
Rscript Cursor_repo/00_prepare_data.R
Rscript Cursor_repo/01_occupancy_yearwise.R
# ...
Rscript Cursor_repo/05_figures.R
```

Edit design lists and mix maps only in [`config.R`](config.R).

Outputs go to `outputs/`; figures to `outputs/figures/`; intermediates to `intermediates/`.
