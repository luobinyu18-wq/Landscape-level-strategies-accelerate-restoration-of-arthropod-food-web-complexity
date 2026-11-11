# Continuous habitat cover and recovery rate

Separate nonlinear recovery models use all 50 restored plots, continuous habitat cover, county random effects and landscape-specific uncertain intact targets. The setup is `inputs/setup.rds`, with readable inputs in `data/`.

From this directory:

```sh
Rscript code/run_models.R .
Rscript code/summarize_grouped_continuous.R .
Rscript code/plot_continuous_cover.R
```

The commands fit the models, summarize their results and generate Supplementary Figure 19. Curves show fitted recovery rates across continuous cover, with uncertainty intervals. Retain the other numbered modules for shared inputs. Requires R with rstan, posterior, jsonlite and ggplot2, plus a C++ toolchain for fitting. Software versions are recorded in `../Environment/`.
