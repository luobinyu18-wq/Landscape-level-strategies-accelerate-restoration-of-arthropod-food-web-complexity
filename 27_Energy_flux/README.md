# Food-web energy flux

Calculates feeding-preference matrices and sampling-standardized energy-flux indices for 70 plots. The workflow combines feeding traits, body-size overlap, spatial overlap, prey protection, metabolic demand and assimilation efficiency.

## Run

```sh
Rscript run_energy_flux.R
```

The script locates inputs relative to its own directory. Optional arguments are `--plot=AG-1` and `--output-dir=PATH`. Requires R packages `vegan` and `fluxweb`; versions are listed in `../Environment/R_package_versions.csv`.

## Inputs

- `inputs/plot_guild_inputs.csv`: plot-level biomass, biomass-specific metabolic rates, body-size distributions, feeding traits, vertical distributions and nitrogen proportions. Join records by `plot` and `Group`.

`Metabolism_perBiomass` supplies the metabolic rates (W/g) used in the energy-flux calculation. `MassMean` and `MassSD` describe log10 body mass in mg. `PropN` is nitrogen mass fraction. The five basal resources precede the animal groups. Four zero-biomass control rows retain the computational template and are excluded from biological summaries. Numerical body-size overlap is rounded to three decimals and feeding preferences to five decimals.

## Outputs

Results are written to `generated/`:

- `plot_energy_flux.csv`: total, canopy, ground-active and resource-pathway flux indices.
- `energy_flux_links.csv`: prey-to-consumer fluxes.
- `node_energy_budget.csv`: metabolic rates, assimilation efficiencies and node energy budgets.
- `food_web_networks.rds`: node tables, feeding-preference matrices and calculated flux matrices.
- `sessionInfo.txt`: the run environment.

Flux indices retain the numerical biomass scale supplied in the input table. `calculated_flux` records the solver output; `energy_flux_index` is available for networks satisfying nonnegative flow and energy balance. Failed balances are flagged, with their analysis indices recorded as `NA`. Figure-specific display scaling is applied by the plotting scripts.
