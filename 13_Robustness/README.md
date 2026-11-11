# Network robustness

`inputs/archived_simulation/` contains 70 adjacency/biomass pairs. Matrices have resource rows and consumer columns; `*-Abundance.csv` supplies the `Biomass` ordering variable. Plot groups come from `../01_Primary_recovery/sources/plot_metadata.csv`.

Run from this directory:

```sh
Rscript code/run_original_auc.R --simulate --nsim=1000 --seed=20260923 --output=results/simulation
Rscript code/summarize_auc_effects.R --simulation-dir=results/simulation --output=results/effects
```

Simulation uses random and ascending-biomass removal, with 1,000 repetitions per setting. Rewiring is fixed at 0.5 while extinction varies 0.10-0.75, or extinction is fixed at 0.5 while rewiring varies 0-1. `code/common.R` defines both grids.

Outputs include setting-specific AUC and group effects. Plot-level lnRR is the log ratio of mean ascending-biomass to mean random AUC. The effect model integrates a Gaussian plot random intercept. Requires base R. Retain `reference/current_accepted/`, which supplies its numerical posterior implementation.

`removal_comparison/` contains the reported lnRR comparison and Supplementary Figure 12. `covariate_analysis/` contains random-removal AUC, structural-covariate models and Supplementary Figure 26; its landscape and network inputs are in `../16_Network_covariates_null/`. Each subdirectory has its own run commands.
