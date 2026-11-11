# Spatial residual diagnostics

Moran's I is calculated from conditional residuals of the primary recovery model with county effects and landscape-specific uncertain intact targets, using the posterior and matching inputs generated in `../01_Primary_recovery/`. Plot coordinates in decimal degrees are supplied in `inputs/plot_coordinates.csv`.

From this directory:

```sh
Rscript code/run_moran_diagnostics.R
Rscript code/plot_spatial_diagnostics.R
```

Run the primary recovery workflow first. Outputs are written to `results/` and `figures/`. Retain module 01 alongside this directory. Requires R, the primary model's posterior dependencies, spatial-testing packages listed in `../Environment/`, and ggplot2.
