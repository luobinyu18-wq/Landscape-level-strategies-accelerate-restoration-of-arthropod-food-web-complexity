#!/usr/bin/env Rscript

full <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", full[grepl("^--file=", full)][1])
script <- gsub("~+~", " ", script, fixed = TRUE)
source(file.path(dirname(script), "common.R"))
root <- package_root()
args <- commandArgs(trailingOnly = TRUE)
if (any(!grepl("^--(input|simulation-dir|output)=", args))) stop("Supported options: --simulation-dir=/path, --input=/path/to/simulation.csv, --output=/path.")
if (any(startsWith(args, "--input=")) && any(startsWith(args, "--simulation-dir="))) stop("Supply either --input or --simulation-dir, not both.")
simulation_dir <- option_value(args, "simulation-dir", file.path(root, "results/simulation"))
input <- option_value(args, "input", file.path(simulation_dir, "auc_simulation_summary.csv"))

simulation <- validate_simulation(root, input, minimum_nsim = 1000L)
groups <- plot_groups(root)
effects <- lapply(c("fixed_rewiring", "fixed_extinction"), function(scenario) {
  d <- simulation[simulation$scenario == scenario, , drop = FALSE]
  means <- aggregate(cbind(random_mean, sorted_mean) ~ plot_id, d, mean)
  means <- means[match(expected_plot_ids(), means$plot_id), , drop = FALSE]
  data.frame(plot.ID = means$plot_id, NO = unname(groups[means$plot_id]),
    Random = means$random_mean, Sorted = means$sorted_mean,
    RR = means$sorted_mean / means$random_mean,
    lnRR = log(means$sorted_mean / means$random_mean))
})
names(effects) <- c("fixed_rewiring", "fixed_extinction")
output <- option_value(args, "output", file.path(root, "results/effects"))
dir.create(output, recursive = TRUE, showWarnings = FALSE)
output <- normalizePath(output, mustWork = TRUE)
input_dir <- file.path(output, "original_ascending_lnrr", "inputs")
result_dir <- file.path(output, "original_ascending_lnrr", "marginalized_intervals", "results")
dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
for (scenario in names(effects)) {
  write.csv(effects[[scenario]], file.path(input_dir, paste0(scenario, "_original_model_data.csv")), row.names = FALSE)
}
environment <- new.env(parent = globalenv())
environment$commandArgs <- function(trailingOnly = FALSE) output
sys.source(file.path(root, "reference", "current_accepted", "integrate_auc_posterior.R"), envir = environment)
writeLines(c("Effects computed from the current-input simulation; no historical aggregate results were used.",
  paste("Simulation MD5:", unname(tools::md5sum(input))),
  paste("Repetitions per strategy and parameter:", unique(simulation$nsim)),
  "70 complete plots per scenario: NG=10, ED=10, HH=22, LH=28.",
  "lnRR = log(mean Sorted AUC / mean Random AUC), averaging over the non-fixed parameter grid.",
  "Original Gaussian model and priors; exact marginal posterior evaluated by numerical quadrature."),
  file.path(output, "simulation_effects_metadata.txt"))
capture.output(sessionInfo(), file = file.path(output, "session_info.txt"))
cat("Current-input lnRR intervals calculated with deterministic quadrature.\n")
cat("Results:", result_dir, "\n")
