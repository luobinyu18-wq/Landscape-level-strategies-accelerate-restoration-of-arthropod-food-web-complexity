#!/usr/bin/env Rscript

arguments_full <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", arguments_full[grepl("^--file=", arguments_full)][1])
script <- gsub("~+~", " ", script, fixed = TRUE)
source(file.path(dirname(script), "common.R"))
root <- package_root()
args <- commandArgs(trailingOnly = TRUE)
simulate <- "--simulate" %in% args
known <- grepl("^--(simulate|validate)$|^--(output|seed|nsim)=", args)
if (any(!known)) stop("Unknown arguments: ", paste(args[!known], collapse = " "))
if (simulate && "--validate" %in% args) stop("Choose either --simulate or --validate.")
plot_ids <- expected_plot_ids()
files <- list.files(file.path(root, "inputs", "archived_simulation"), pattern = "-matrix_Adjacency\\.csv$")
stopifnot(length(files) == 70L, setequal(sub("-matrix_Adjacency.csv$", "", files), plot_ids))
groups <- plot_groups(root)
inputs <- setNames(lapply(plot_ids, function(plot) load_plot(root, plot)), plot_ids)
fingerprints <- input_fingerprints(root)
stopifnot(!anyNA(fingerprints))
audit <- do.call(rbind, lapply(plot_ids, function(plot) {
  x <- inputs[[plot]]
  data.frame(plot_id = plot, group = unname(groups[plot]),
    resource_rows = nrow(x$matrix), consumer_columns = ncol(x$matrix),
    source_biomass_rows = nrow(x$source),
    complete_finite_biomass = all(is.finite(x$biomass)),
    nonnegative_matrix_and_biomass = all(x$matrix >= 0) && all(x$biomass >= 0))
}))
output <- option_value(args, "output", file.path(root, if (simulate) "results/simulation" else "results/diagnostics"))
dir.create(output, recursive = TRUE, showWarnings = FALSE)
output <- normalizePath(output, mustWork = TRUE)
write.csv(audit, file.path(output, "network_input_audit.csv"), row.names = FALSE)
cat("Validated all 70 current network and biomass inputs; all aligned biomass values are finite.\n")
cat("Groups: NG=10, ED=10, HH=22, LH=28.\n")
if (!simulate) {
  cat("Validation only: no AUC simulation or effect-size calculation was performed.\n")
  quit(status = 0L)
}
nsim_value <- as.numeric(option_value(args, "nsim", "1000"))
seed_value <- as.numeric(option_value(args, "seed", "20260923"))
stopifnot(length(nsim_value) == 1L, is.finite(nsim_value), nsim_value > 0,
  nsim_value == as.integer(nsim_value), length(seed_value) == 1L,
  is.finite(seed_value), seed_value >= 0, seed_value < .Machine$integer.max - 7026L,
  seed_value == as.integer(seed_value))
nsim <- as.integer(nsim_value)
seed <- as.integer(seed_value)
calculate_robustness <- load_robustness_function(root)
grid <- parameter_grid()
dir.create(file.path(output, "per_plot"), showWarnings = FALSE)
writeLines(c("Seeded simulation using current packaged inputs and the original ascending-biomass algorithm.",
  paste("R:", R.version.string), paste("seed:", seed), paste("simulations per strategy/parameter:", nsim),
  "RNG: Mersenne-Twister, Inversion, Rejection; seed + plot_index*100 + parameter_index.",
  "Input, algorithm and landscape-metadata MD5 fingerprints are stored in every result row.",
  if (nsim < 1000L) "Fewer than 1000 repetitions: executability check only, not formal effect-size input." else "1000 or more repetitions per strategy and parameter."),
  file.path(output, "simulation_metadata.txt"))
all_results <- vector("list", length(plot_ids))
for (i in seq_along(plot_ids)) {
  plot <- plot_ids[i]
  x <- inputs[[plot]]
  rows <- lapply(seq_len(nrow(grid)), function(j) {
    setting_seed <- seed + i * 100L + j
    set.seed(setting_seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    random <- replicate(nsim, calculate_robustness(x$matrix, x$biomass,
      rewiring_prob = grid$rewiring_prob[j], extinction_threshold = grid$extinction_threshold[j], random = TRUE))
    sorted <- replicate(nsim, calculate_robustness(x$matrix, x$biomass,
      rewiring_prob = grid$rewiring_prob[j], extinction_threshold = grid$extinction_threshold[j], random = FALSE))
    stopifnot(all(is.finite(random)), all(is.finite(sorted)))
    data.frame(plot_id = plot, grid[j, ], random_mean = mean(random), random_sd = sd(random),
      sorted_mean = mean(sorted), sorted_sd = sd(sorted), nsim = nsim, seed = setting_seed,
      input_version = "current_inputs", fingerprints[i, -1, drop = FALSE])
  })
  all_results[[i]] <- do.call(rbind, rows)
  write.csv(all_results[[i]], file.path(output, "per_plot", paste0(plot, "_auc.csv")), row.names = FALSE)
  cat("Completed", plot, "(", i, "/70)\n"); flush.console()
}
write.csv(do.call(rbind, all_results), file.path(output, "auc_simulation_summary.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(output, "session_info.txt"))
