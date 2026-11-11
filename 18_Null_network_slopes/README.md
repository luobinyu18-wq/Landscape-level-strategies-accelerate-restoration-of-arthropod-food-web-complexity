# Observed and null-network slopes

This analysis uses 50 restored plots and 999 randomized networks per plot. Models contain log(1+age), continuous cover, their interaction and county random intercepts. Inputs come from modules 09, 13 and 16.

Randomization retains nodes, biomass, basal links, self-links and consumer prey-link counts/weights, rearranging animal prey within feeding and activity-stratum constraints.

First run the formal 999-network analysis in `../16_Network_covariates_null/` and the random-removal simulation in `../13_Robustness/covariate_analysis/`, following their READMEs. Then, from this directory:

```sh
Rscript code/prepare_null_inputs.R
Rscript code/validate_auc_engine.R --workers=6
Rscript code/run_null_auc.R --inner=1000 --workers=6 --resume
Rscript code/join_auc_inputs.R
Rscript code/fit_slope_models.R
Rscript code/compare_and_plot.R
```

Each null realization supplies a separate 50-plot model. Observed posterior intervals describe coefficient uncertainty; null-reference intervals describe variation among 999 null posterior medians.

The commands generate null-network inputs in `inputs/`, AUC and slope summaries in `results/`, and Supplementary Figure 25 in `figures/`. Requires R with igraph, vegan, Rcpp, matrixStats, digest, jsonlite, rstan, ggplot2 and scales, plus a C++ toolchain.
