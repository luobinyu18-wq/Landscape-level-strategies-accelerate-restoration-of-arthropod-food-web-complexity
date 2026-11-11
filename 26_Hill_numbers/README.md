# Hill numbers and Supplementary Figure 3

The input is `../00_Raw_arthropods/data/Arthropod_abundance_body_length.csv`. Analysis uses the 70 `_Total` fields; blank abundance entries contribute zero in the analytical matrix.

From this directory:

```sh
Rscript code/run_hill_numbers.R --run
Rscript code/plot_hill_numbers.R
```

The first command calculates diversity and plots; the second redraws saved results. iNEXT uses q=0, 1 and 2, abundance data, 40 knots, twice-sample-size endpoints, 50 bootstrap replicates and seed 20260923.

The commands write estimates, 95% intervals and regressions to `results/current/`, seven-column summaries for restored and reference plots to `data/`, and figures to `figures/`. `Observed` is observed diversity and `Estimator` asymptotic diversity.

Regressions use 50 restored plots: age panels split by cover (22/28); cover panels split at ten years (33/17). Requires R with iNEXT, ggplot2, patchwork and ragg.
