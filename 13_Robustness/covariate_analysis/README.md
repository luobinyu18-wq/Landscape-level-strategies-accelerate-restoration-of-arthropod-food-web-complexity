# Robustness and structural covariates

Inputs come from the parent `13_Robustness/` directory (70 networks and the AUC algorithm) and `../../16_Network_covariates_null/` (structure and plot covariates). Regressions use 50 restored plots.

AUC summarizes resource-row and consumer-column counts over removal steps, normalized by steps times their initial combined count. Each scenario averages setting-specific means: fixed rewiring 0.5 with 14 extinction thresholds, or fixed extinction 0.5 with 11 rewiring probabilities.

First run the input preparation and network-metric commands in `../../16_Network_covariates_null/README.md`. Then, from this directory:

```sh
Rscript code/run_current_original_auc.R --simulate --nsim=1000 --seed=20260923 --workers=6 --resume
Rscript code/robustness_models.R
Rscript code/make_figures.R
Rscript code/influence_sensitivity.R
```

These commands generate plot-setting and plot-scenario summaries in `results/original_auc/` and Supplementary Figure 26 in `figures/`. Coefficient tables include county-random-intercept and county-fixed HC3 specifications; county-block sign results are bootstrap tail fractions. Requires R with lme4, lmerTest, sandwich, ggplot2, digest and jsonlite.
