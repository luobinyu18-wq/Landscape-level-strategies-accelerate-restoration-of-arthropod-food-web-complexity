# Recovery functions and cross-validation

Negative-exponential, anchored-logistic and hyperbolic recovery functions share county effects, landscape-specific uncertain intact targets and priors matched on half-gap recovery time. Inputs and folds are in `inputs/`. Cross-validation uses two repetitions of five plot-blocked folds, withholding all 16 attributes together. Independent intact reference information is retained in each training fit, which estimates the targets jointly with recovery rates.

Run the primary recovery model first, then execute these commands from the package root:

```sh
Rscript 03_model_forms/code/run_models.R 03_model_forms full
Rscript 03_model_forms/code/run_models.R 03_model_forms cv
Rscript 03_model_forms/code/summarize_forms.R 03_model_forms summarize
Rscript 03_model_forms/code/score_cv.R 03_model_forms
```

These commands fit the models and produce Supplementary Figure 16 and Table 4. Curves are normalized to each posterior draw's landscape-specific intact target; observations use the matching landscape's primary posterior median target.

Retain `01_Primary_recovery/`. Requires R/Stan, posterior, jsonlite, ggplot2, patchwork and a compatible C++ toolchain for fitting.
