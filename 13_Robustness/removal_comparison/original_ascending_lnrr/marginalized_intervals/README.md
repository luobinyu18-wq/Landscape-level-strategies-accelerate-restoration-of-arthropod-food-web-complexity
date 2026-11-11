# Ranked-removal posterior summaries

The scripts generate `results/quadrature_group_effects.csv` and `results/quadrature_high_low_contrasts.csv`, containing group estimates, contrasts and 50%, 80% and 95% posterior intervals.

Run scripts with the `removal_comparison` directory as their argument:

- `code/prepare_original_inputs.R` with `--write` prepares model inputs from the source tables.
- `code/integrate_auc_posterior.R` computes numerical posterior summaries.
- `code/plot_current_lnrr.R` creates figures from those summaries.
- `code/recalculate_intervals.R` provides MCMC computation using `code/auc_lnrr_marginal.stan`.

Both computations use a Gaussian group model with the plot random intercept integrated analytically. See `../../README.md` for inputs, sample sizes and complete commands. Numerical integration uses base R; MCMC requires rstan.
