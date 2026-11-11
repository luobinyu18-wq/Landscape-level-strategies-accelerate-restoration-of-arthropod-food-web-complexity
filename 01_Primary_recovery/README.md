# Primary recovery model

The joint negative-exponential model uses 50 restored plots, 16 attributes, county effects on log recovery rates, attribute-by-landscape Gaussian residual errors and landscape-specific uncertain intact reference means. The high- and low-cover references comprise four and six intact plots. Each reference mean follows a Student-t distribution with n-1 degrees of freedom and scale SD/sqrt(n).

`sources/` contains the restored-plot table, recorded landscape assignments, fixed initial values, intact observations and intact landscape cover. `run_recovery.R` checks the prepared model inputs and exports `byst.csv` and `bystl.csv` into `generated/`. The model uses `inputs/setup.rds` and writes its posterior to `fits/distributional_AIG.rds`. Recovery percentages use each draw's corresponding intact target; T90 uses a county effect of zero.

From this directory:

```sh
Rscript run_recovery.R
Rscript run_recovery.R --refit
```

The default command prepares and checks inputs. `--refit` fits the model, summarizes it and draws Figures 3-4. After fitting, `--summarize` repeats summaries and plots, and `--figures` only redraws the figures. Outputs are created in `fits/`, `results/`, `figure_data/` and `figures/`. To draw the response-letter comparisons, first complete module 05, then run `Rscript code/export_response_comparison.R .`. Requires R with rstan, posterior, jsonlite, ggplot2 and gridExtra; fitting requires a C++ toolchain.
