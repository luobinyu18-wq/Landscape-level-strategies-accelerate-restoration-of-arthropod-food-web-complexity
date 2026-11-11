# Figure 2 energy-flux display

`inputs/saved_plot_energy_links.csv` supplies ten intact and ten severely degraded plots. Six pathways partition total flux: living plants, litter, fungi, bacteria, soil organic matter and animal predation.

Stored flux values are multiplied by 2 for the reported units (μW m⁻²); raw and converted values are written separately. These are sampling-standardized energy-flux indices. Bars show pathway means, points show individual plot totals, and standard deviations are calculated across the ten totals.

From this directory:

```sh
python3 code/redraw_figure2.py --scale 2 --unit-label 'Total energy flux (μW m⁻²)'
```

Add `--stacked-only` to redraw from the existing display table. Output `Figure2_stacked_bars_with_individual_points.pdf/png` supplies the bar-chart component. Plot data, channel summaries and point positions are in `results/`. Requires Python with pandas, numpy and matplotlib.
