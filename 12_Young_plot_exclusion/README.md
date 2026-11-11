# Sensitivity to early restoration stages

Excluding plots restored for 1-5 years retains 32 plots: 14 high-cover and 18 low-cover, aged 6-29 years across five counties. The model retains the primary transformations, initial values, intact-reference distribution, priors and county structure.

Inputs are in `inputs/`. Run the primary recovery model first, then execute these commands from this directory:

```sh
Rscript code/run_exclusion.R .
Rscript code/summarize_exclusion.R .
Rscript code/check_predictive_fit.R .
Rscript code/plot_exclusion_combined.R .
```

Outputs compare recovery rates and times to 90% recovery with the full-data model and include Supplementary Figure 24. Retain `../01_Primary_recovery/` for the matched comparison. Requires R/Stan and the primary-model summary and plotting dependencies; model fitting requires a C++ toolchain.
