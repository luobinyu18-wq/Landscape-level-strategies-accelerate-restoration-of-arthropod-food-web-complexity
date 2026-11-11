#!/usr/bin/env Rscript

full_args <- commandArgs(trailingOnly = FALSE)
script_arg <- full_args[grepl("^--file=", full_args)]
if (length(script_arg) != 1L) stop("Run with Rscript as documented in README.md.")
script <- gsub("~+~", " ", sub("^--file=", "", script_arg), fixed = TRUE)
root <- dirname(normalizePath(script, mustWork = TRUE))
args <- commandArgs(trailingOnly = TRUE)
if ("--help" %in% args) {
  cat("Rscript 'Extended figure.R' [--task=check|landscape|orders|taxa|structure|partitioning|cover|auc]\n",
      "  [--input-dir=/path] [--output-dir=/path] [--auc-input=/path/to/current_simulation.csv] [--fit]\n",
      "Default task is check. Only --task=cover --fit permits Bayesian fitting.\n", sep = "")
  quit(status = 0L)
}
if (any(!grepl("^--(task|input-dir|output-dir|auc-input)=|^--fit$", args))) stop("Unrecognized option; use --help.")
option <- function(name, default) {
  matches <- args[startsWith(args, paste0("--", name, "="))]
  if (length(matches) > 1L) stop("Repeated option: ", name)
  if (length(matches)) sub(paste0("^--", name, "="), "", matches) else default
}
task <- option("task", "check")
tasks <- c("check", "landscape", "orders", "taxa", "structure", "partitioning", "cover", "auc")
if (!task %in% tasks) stop("Unknown task: ", task)
if ("--fit" %in% args && task != "cover") stop("--fit is only valid with --task=cover.")
input_dir <- normalizePath(option("input-dir", file.path(root, "inputs")), mustWork = TRUE)
output_dir <- option("output-dir", file.path(root, "generated", task))
for (file in c("common.R", "posterior_helpers.R", "cover_effects.R", "structure_robustness.R", "descriptive_figures.R"))
  source(file.path(root, "code", file), local = TRUE)
dat <- validate_extended_inputs(input_dir)
if (task == "check") {
  cat("No files written, figures generated or models fitted.\n")
  quit(status = 0L)
}
switch(task,
  landscape = run_landscape_distribution(dat, output_dir),
  orders = run_order_figure(input_dir, output_dir),
  taxa = run_taxonomic_figures(input_dir, output_dir),
  structure = run_structure_relationships(dat, output_dir),
  partitioning = run_hierarchical_partitioning(dat, output_dir),
  cover = run_cover_effects(dat, output_dir, fit = "--fit" %in% args),
  auc = run_current_auc_figures(root,
    option("auc-input", file.path(root, "..", "13_Robustness",
      "results", "simulation", "auc_simulation_summary.csv")), output_dir))
capture.output(sessionInfo(), file = file.path(output_dir, "session_info.txt"))
