# Intact-reference sensitivity

Fixed intact targets are the observed mean and mean minus/plus one sample standard deviation within each landscape-specific intact reference group. Each scenario retains county effects and estimates time to 90% of its own target. The sample SD describes variation among intact sites.

Scenario inputs are in `inputs/scenario_targets.csv` and the scenario-specific setup files. Run the primary recovery model first, then execute these commands from the package root:

```sh
Rscript 05_AIG_SD_sensitivity/code/run_aig_sensitivity.R 05_AIG_SD_sensitivity
Rscript 05_AIG_SD_sensitivity/code/summarize_aig_sensitivity.R 05_AIG_SD_sensitivity
Rscript 05_AIG_SD_sensitivity/code/plot_aig_sensitivity.R 05_AIG_SD_sensitivity
```

The commands fit all three target scenarios and write outputs to `results/` and `figures/` (Supplementary Figure 21). Requires R/Stan and the primary-model dependencies.
