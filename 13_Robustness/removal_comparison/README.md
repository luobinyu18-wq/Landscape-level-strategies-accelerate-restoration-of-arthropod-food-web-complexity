# Ascending-biomass removal and robustness

Plot-level effects are `lnRR = log(mean ascending-biomass AUC / mean random AUC)`. Means average across the varying parameter within each scenario. Source tables are in `inputs/`; the first command prepares the plot-level model inputs.

The fixed-rewiring comparison has 66 complete pairs (10 intact, 9 degraded, 22 high-cover, 25 low-cover). Fixed extinction has 70 pairs (10, 10, 22, 28).

From this directory:

```sh
Rscript original_ascending_lnrr/marginalized_intervals/code/prepare_original_inputs.R . --write
Rscript original_ascending_lnrr/marginalized_intervals/code/integrate_auc_posterior.R .
Rscript original_ascending_lnrr/marginalized_intervals/code/plot_current_lnrr.R .
```

These compute and plot Gaussian group effects with the plot random intercept integrated analytically. They generate posterior summaries in `original_ascending_lnrr/marginalized_intervals/results/` and Supplementary Figure 12 in `figures/`. Optional MCMC computation uses `code/recalculate_intervals.R` in the same nested directory, with this module as its argument. Input preparation requires dplyr and tidyr; numerical integration uses base R; optional MCMC requires rstan.
