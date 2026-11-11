# Network structure and conditional null models

Inputs combine modules 00 (abundance), 01 (plot metadata), 09 (guild traits), 13 (network matrices) and 15 (landscape metadata). Structural metrics cover 70 networks; landscape models use 50 restored plots.

Randomization preserves nodes, biomass, link counts, basal links and consumer link-weight sets while rearranging eligible animal-prey links. It uses 999 realizations per plot.

From this directory:

```sh
python3 code/prepare_covariates.py
Rscript code/network_null.R --draws=999 --phase=formal
Rscript code/covariate_models.R
Rscript code/null_effect_models.R
Rscript code/robust_covariate_checks.R
Rscript code/make_figures.R
```

The commands generate plot covariates and runtime metadata in `inputs/`, structural metrics, null summaries and coefficients in `results/`, and comparisons in `figures/`. These outputs also feed `../13_Robustness/covariate_analysis/` and module 18. Displayed coefficients use county fixed effects and HC3 95% confidence intervals. Requires Python and R with igraph, vegan, lme4, lmerTest, ggplot2 and patchwork; sandwich supports HC3 calculations.
