# Habitat cover and mean distance

`inputs/Heterogeneity.csv` contains arithmetic mean distances, in metres, from restored grasslands to surrounding semi-natural habitat patches within 500 m. The analysis uses 42 positive-distance plots; eight zero-distance records remain in the source data.

Matched models include continuous cover, elevation, county effects and landscape-specific uncertain intact targets, with/without distance. Cover effects are per ten percentage points and distance effects per 100 m. Exponentiated coefficients are recovery-rate multipliers.

From this directory:

```sh
Rscript code/run_landscape_distance.R .
Rscript code/summarize_landscape_distance.R .
```

The 42-plot baseline and scaling come from module 20. Outputs include `results/effects_readable.csv`, `results/cover_effect_comparison.csv` and Supplementary Figure 30 in `figures/`. Retain module 20 and its upstream inputs. Requires the primary R/Stan environment and plotting dependencies.
