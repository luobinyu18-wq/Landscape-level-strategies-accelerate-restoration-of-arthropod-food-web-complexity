# Grassland arthropod food web recovery: data and code

Companion data and analysis code for *Landscape-level strategies accelerate restoration of arthropod food web complexity*.

## Contents

- `FIGURE_INDEX.csv` links figures and tables to their data and analysis entry points.
- `00_Raw_arthropods/` contains the shared abundance and mean body-length table.
- `01_Primary_recovery/` contains recovery-model source data, preprocessing and the primary model.
- `13_Robustness/` contains network inputs, AUC simulations, removal-strategy comparisons and covariate analyses.
- `25_Metabolic_calculations/` and `26_Hill_numbers/` contain their respective inputs and analysis code.
- `27_Energy_flux/` contains plot-level inputs and code for feeding-preference matrices and energy-flux calculation.
- Numbered modules contain analysis inputs and code.
- `Environment/` records software versions and dependencies.

Keep the relative directory structure intact because analyses share inputs and generated outputs. Each module README gives its commands and working directory. Run fitting or simulation before summarizing and plotting; the scripts create their output directories. Full Bayesian fitting and null-network simulations can require substantial computation.

## Main analyses

Modules 02-12 and 19-22 contain recovery, reference, landscape and sampling sensitivities. Modules 16 and 18 contain network-null analyses; modules 15 and 23 contain additional figures. Module 24 provides additional source data.

From this directory, fit the primary model and generate Figures 3-4 with:

```sh
Rscript 01_Primary_recovery/run_recovery.R --refit
```

Run this model before the recovery sensitivity modules. The primary model jointly estimates recovery for 22 high-cover and 28 low-cover restored plots, with county effects and separate uncertain intact reference means for high- and low-cover landscapes. `FIGURE_INDEX.csv` lists plotting commands and generated output paths; follow each module README for the preceding analysis steps.

## Data conventions

- Plot prefixes `AG`, `NG` and `ED` identify restored, intact and severely degraded grasslands. Join tables using plot identifiers.
- `Taxon name` gives the taxonomic label for each record. `Taxon_ID` distinguishes records that share the same label.
- `<plot>_Total` contains abundance with the study's sampling conversions. `<plot>_Mean_body_length_mm` contains paired mean body length in millimetres. Abundance analyses use the `_Total` columns.
- Age and recovery time are in years; the exponential recovery-rate parameter is in year^-1.
- Energy-flux indices follow the study's sampling standardization. Ground-active labels identify sampled epigeic consumers.
- Missing values and zeros have distinct meanings; each analysis specifies its handling in code.

R and Python dependencies are listed in `Environment/` and module READMEs. R/Stan fitting requires a compatible C++ toolchain.
