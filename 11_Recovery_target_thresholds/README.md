# Recovery target thresholds

This analysis summarizes times to 80%, 90% and 95% of each posterior intact target using `../01_Primary_recovery/`. The county effect is set to zero.

For target fraction q, time is `log((U-c)/((1-q)*U))/b`. Values are zero when the initial state already meets the target. Ratios with zero denominators are undefined.

From this directory:

```sh
Rscript code/summarize_target_thresholds.R .
```

Run the primary recovery model and its summary first. This command uses the resulting posterior and writes readable and full-precision summaries to `results/`, including Supplementary Table 7. Retain the primary-model module in its sibling location. Requires R and the primary posterior-summary dependencies.
