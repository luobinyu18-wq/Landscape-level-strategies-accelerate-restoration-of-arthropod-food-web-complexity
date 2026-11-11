# Food-web resolution sensitivity

The 70-plot inputs are `inputs/plot_guild_inputs.csv` and `inputs/saved_flux_edges.csv`. The analysis compares 15 coarse groups, 29 original groups and 58 virtual size nodes; these are regional definitions, with each plot retaining its present groups and five basal resources.

Coarse nodes combine compatible trait groups. Fine nodes divide groups at mean log10 body mass. Biomass and metabolic demand are conserved. Mappings are in `inputs/group_mapping_15_29_58.csv`.

From this directory:

```sh
python3 code/build_resolution_scenarios.py
Rscript code/run_resolution_sensitivity.R
Rscript code/summarize_resolution_sensitivity.R
Rscript code/plot_resolution_sensitivity.R .
```

Outputs are written to `results/` and `figures/` (Supplementary Figure 23). The figure uses 70 plots for structural correlations and 50 restored plots for structural models. Energy comparisons exclude AG-7 because its fine-resolution reconstruction produced self-loop-dominated flux amplification: coarse correlations use 67 paired plots, fine correlations use 41, and all three energy models use the same 32 restored plots. Figure-specific results are saved as `figure_resolution_*.csv`, alongside the full-data reconstruction summaries. Requires Python and R packages listed in the script imports and `../Environment/`.
