# Habitat cover and composition

Composition is the within-semi-natural share of intact grassland, shrubland and river habitat in 500 m buffers. Analysis uses 42 positive-cover plots. Shrubland and river shares enter the rate model with intact grassland as the reference; their coefficients describe habitat substitution at fixed total cover. A 41-plot sensitivity excludes the single river-only landscape.

Matched models retain elevation, county effects and landscape-specific uncertain intact targets. Inputs and the 42-plot baseline come from module 20.

From this directory:

```sh
Rscript code/run_landscape_composition.R .
Rscript code/summarize_landscape_composition.R .
```

The commands write cover/composition effects and model summaries to `results/`, and Supplementary Figure 29 to `figures/Landscape_cover_composition_effects.pdf`. Run module 20 first and retain its upstream dependencies. Requires the primary R/Stan environment and plotting packages, with a C++ toolchain for fitting.
