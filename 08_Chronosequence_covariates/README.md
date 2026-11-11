# Chronosequence covariates

This analysis relates restoration age to semi-natural habitat cover, elevation and county across 50 restored plots. The elevation input and plot matching tables are in `inputs/`.

From the package root:

```sh
Rscript 08_Chronosequence_covariates/code/import_elevation.R 08_Chronosequence_covariates 08_Chronosequence_covariates/inputs/elevation_source.csv
Rscript 08_Chronosequence_covariates/code/check_chronosequence.R 08_Chronosequence_covariates
Rscript 08_Chronosequence_covariates/code/plot_chronosequence.R 08_Chronosequence_covariates
```

The commands generate Spearman and partial rank correlations, Kruskal-Wallis and ANOVA comparisons, county sensitivity summaries and Supplementary Figure 22 in `figures/`. Retain shared recovery metadata in neighbouring modules. Requires R and plotting dependencies recorded in `../Environment/`.
