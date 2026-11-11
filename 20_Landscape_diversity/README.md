# Habitat cover and diversity

Shannon diversity uses relative areas of intact grassland, shrubland and river habitat within 500 m. Zero-cover plots receive diversity zero; a matched comparison uses the 42 positive-cover plots.

Inputs are in `inputs/`, with references and initial values from modules 01 and 06 and elevation from module 08. Models fit continuous cover and elevation, with/without diversity, retaining county effects and landscape-specific uncertain intact targets. Cover is scaled per ten percentage points; diversity and elevation per sample SD.

From this directory:

```sh
Rscript code/run_landscape_diversity.R .
Rscript code/summarize_landscape_diversity.R .
```

The commands write coefficient summaries, recovery-rate multipliers and model diagnostics to `results/`, and Supplementary Figure 28 to `figures/`. The 42-plot baseline also supplies modules 21-22. Requires the primary R/Stan environment and plotting dependencies. Keep neighbouring input modules in place.
