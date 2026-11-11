# Recovery-prior sensitivity

This analysis varies the mean-rate prior, among-attribute rate-variation prior, or both. The four specifications are listed in `inputs/prior_configurations.csv`. Run the primary recovery model first to generate the baseline posterior in `../01_Primary_recovery/`.

From this directory:

```sh
Rscript code/run_prior_sensitivity.R .
Rscript code/summarize_prior_sensitivity.R .
Rscript code/plot_prior_sensitivity.R .
```

The commands fit the three alternative scenarios, summarize recovery rates and times in `results/`, and generate Supplementary Figures 14-15 in `figures/`. Retain the primary-model module alongside this directory. Requires R with rstan, posterior, jsonlite, ggplot2, patchwork and ragg, plus a C++ toolchain for fitting.
