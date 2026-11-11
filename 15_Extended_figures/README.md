# Supplementary-figure analyses

Inputs are in `inputs/`. Run from this directory:

```sh
Rscript "Extended figure.R" --task=landscape
Rscript "Extended figure.R" --task=taxa
Rscript "Extended figure.R" --task=structure
Rscript "Extended figure.R" --task=partitioning
Rscript "Extended figure.R" --task=cover --fit
```

These produce S1, S6a-b/S7, S8, S9 and S5, respectively, in `generated/<task>/`. The cover task fits Gaussian county-random-intercept models for 50 plots and requires `--fit` on first use.

For S7 alone, run `Rscript "Extended figure.R" --task=orders`. Richness and abundance are calculated from `../00_Raw_arthropods/data/Arthropod_abundance_body_length.csv` using `inputs/Taxon-orders.csv`. Richness counts taxonomic units recorded at least once across the 70 plots.

For S10-S11, run `Rscript "Extended figure.R" --task=auc --auc-input=../13_Robustness/results/simulation/auc_simulation_summary.csv` after running the simulation command in `../13_Robustness/README.md`. Relationships use `AUC=a+b*log(x+offset)`.

Use `--input-dir` or `--output-dir` for alternative directories. S6c is generated in module 23. Requires R with brms, posterior, lme4, glmm.hp, performance, ggplot2, ggdist, patchwork and tidyr. Fitting requires a C++ toolchain.
