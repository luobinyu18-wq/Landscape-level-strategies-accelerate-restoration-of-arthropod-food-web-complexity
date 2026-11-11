# Habitat-cover classification thresholds

This analysis uses empirical cover percentiles 33, 50 and 67, with cutpoints 15.6087%, 24.3705% and 34.9470%. High/low group sizes are 33/17, 25/25 and 17/33. The primary 22/28 grouping is supplied separately for comparison. Intact references are regrouped at each cutpoint and their means and uncertainty are estimated within each resulting landscape group.

Inputs and scenario definitions are in `inputs/`. Run the primary recovery model first, then execute these commands from the package root:

```sh
Rscript 04_Cover_thresholds/code/run_thresholds.R 04_Cover_thresholds
Rscript 04_Cover_thresholds/code/summarize_thresholds.R 04_Cover_thresholds
Rscript 04_Cover_thresholds/code/plot_thresholds.R 04_Cover_thresholds
```

Outputs include recovery times, rates and contrasts in `results/`, with Supplementary Figures 17-18 in `figures/`.

Retain `01_Primary_recovery/`. Requires the primary recovery-model R/Stan environment and plotting packages.
