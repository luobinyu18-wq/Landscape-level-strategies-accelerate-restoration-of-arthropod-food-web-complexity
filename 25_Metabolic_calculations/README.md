# Metabolic calculations

`inputs/study/plot_guild_inputs.csv` contains 70-plot guild records. `inputs/study/metabolic_coefficients.csv` supplies coefficients for Insecta, Arachnida, Progoneata and Chilopoda.

From this directory:

```sh
Rscript run_study_metabolism.R
```

The base-R script writes consumer metabolic rates, assimilation efficiencies and plot summaries to `results/`.

For food-web reconstruction and energy-flux calculation, use `../27_Energy_flux/run_energy_flux.R`.

Key definitions:

- `MassMean`: log10 fresh body mass in mg; grams equal `10^MassMean/1000`.
- `PropN`: nitrogen mass fraction.
- `Metabolism_Wg`: biomass-specific metabolic rate in W/g.
- Calculation temperature: 5.7 degrees C.
- Assimilation efficiency: dimensionless, rounded to two decimals.

Rates cover 1,279 consumers; efficiencies cover 1,629 consumer/resource records. Zero-biomass controls are excluded.

`inputs/historical_example/` separately supplies the three metabolic source-example workbooks, containing five resources and 13 consumers. The study runner uses `inputs/study/`.
