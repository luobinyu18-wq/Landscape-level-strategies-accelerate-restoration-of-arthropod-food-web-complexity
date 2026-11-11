# Elevation sensitivity

The model adds attribute-specific standardized elevation effects to log recovery rate, retaining the primary model's 50 plots, county effects and landscape-specific uncertain intact references. Elevation coefficients are shared between landscape groups. Comparisons use mean elevation and a county effect of zero.

Inputs come from `../01_Primary_recovery/` and `../08_Chronosequence_covariates/inputs/`.

From this directory:

```sh
Rscript code/run_elevation_sensitivity.R .
Rscript code/summarize_elevation_sensitivity.R .
Rscript code/plot_elevation_sensitivity.R .
```

Outputs in `results/` include recovery times, rates, 30-year recovery and elevation coefficients. `figures/Elevation_sensitivity_comparison.pdf` supplies Supplementary Figure 27. Retain the two input modules in their sibling locations. Requires the primary R/Stan environment and plotting packages; model fitting requires a C++ toolchain.
