#!/usr/bin/env Rscript


full <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", full[grepl("^--file=", full)][1])
script <- gsub("~+~", " ", script, fixed = TRUE)
root <- normalizePath(file.path(dirname(script), ".."), mustWork = TRUE)
source_root <- normalizePath(dirname(root), mustWork = TRUE)
source(file.path(source_root, "code", "common.R"))
args <- commandArgs(trailingOnly = TRUE)
known <- grepl("^--(simulate|validate|resume)$|^--(nsim|seed|workers|output)=", args)
if (any(!known)) stop("Unknown options: ", paste(args[!known], collapse = " "))
simulate <- "--simulate" %in% args
if (simulate && "--validate" %in% args) stop("Choose --simulate or --validate.")
integer_option <- function(name, default, low, high = .Machine$integer.max) {
  x <- suppressWarnings(as.numeric(option_value(args, name, default)))
  if (length(x) != 1L || !is.finite(x) || x < low || x > high || x != floor(x)) stop("Invalid --", name)
  as.integer(x)
}
nsim <- integer_option("nsim", "1000", 2L)
seed <- integer_option("seed", "20260923", 0L, .Machine$integer.max - 7026L)
workers <- integer_option("workers", "1", 1L, 32L)
ids <- expected_plot_ids()
grid <- parameter_grid()
inputs <- setNames(lapply(ids, function(id) load_plot(source_root, id)), ids)
fingerprints <- input_fingerprints(source_root)
groups <- plot_groups(source_root)
calculate_robustness <- load_robustness_function(source_root)
stopifnot(nrow(grid) == 25L, length(inputs) == 70L, !anyNA(fingerprints),
          all(names(groups) == ids), all(fingerprints$plot_id == ids))
structural_fingerprint_path <- file.path(dirname(source_root), "16_Network_covariates_null", "inputs/runtime_metadata", "null_input_fingerprints.csv")
structural_fingerprints <- read.csv(structural_fingerprint_path, stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(structural_fingerprints$plot_id), setequal(structural_fingerprints$plot_id, ids))
for (field in c("matrix_md5", "biomass_md5")) stopifnot(identical(fingerprints[[field]],
  structural_fingerprints[[field]][match(ids, structural_fingerprints$plot_id)]))
cat("Validated 70 current matrix/biomass pairs and the unchanged original algorithm.\n")
cat("25 parameter settings, random removal only,", nsim, "replicates per setting.\n")
if (!simulate) {
  cat("Validation only; no outputs written and no simulations performed.\n")
  quit(save = "no", status = 0L)
}
output <- option_value(args, "output", file.path(root, "results", "original_auc"))
dir.create(output, recursive = TRUE, showWarnings = FALSE)
output <- normalizePath(output, mustWork = TRUE)
per_plot <- file.path(output, "per_plot")
dir.create(per_plot, showWarnings = FALSE)
write.csv(grid, file.path(output, "parameter_grid.csv"), row.names = FALSE)
write.csv(fingerprints, file.path(output, "input_fingerprints.csv"), row.names = FALSE)
code_paths <- c(file.path(source_root, "code", "calculate_robustness.R"),
  file.path(source_root, "code", "common.R"), file.path(source_root, "code", "run_original_auc.R"), script)
write.csv(data.frame(file = basename(code_paths), md5 = unname(tools::md5sum(code_paths))),
  file.path(output, "code_fingerprints.csv"), row.names = FALSE)
writeLines(c("Random-removal AUC for 70 matrix/biomass pairs.",
  "All resource rows, including basal resources, are eligible for removal.",
  "AUC aggregates active resource-row and above-threshold consumer-column counts over removal steps, normalized by steps * (nrow + ncol).",
  "Fixed rewiring: 0.5; extinction thresholds: 0.10-0.75 by 0.05 (14 settings).",
  "Fixed extinction: 0.5; rewiring probabilities: 0-1 by 0.1 (11 settings).",
  paste("Replicates per setting:", nsim), paste("Master seed:", seed),
  "Setting seed = master seed + plot_index * 100 + setting_index; RNG: Mersenne-Twister / Inversion / Rejection.",
  "Per-setting MCSE = random_sd / sqrt(nsim); scenario MCSE = sqrt(sum(random_sd^2 / nsim)) / number of settings.",
  paste("R:", R.version.string)), file.path(output, "simulation_metadata.txt"))
resume <- "--resume" %in% args
same_input <- function(d, i) {
  needed <- c("plot_id", "scenario", "parameter", "rewiring_prob", "extinction_threshold",
    "random_mean", "random_sd", "nsim", "seed", "input_version", names(fingerprints)[-1])
  if (!all(needed %in% names(d)) || nrow(d) != nrow(grid)) return(FALSE)
  identical(d$plot_id, rep(ids[i], nrow(grid))) &&
    identical(d$scenario, grid$scenario) && all(abs(d$parameter - grid$parameter) < 1e-12) &&
    all(abs(d$rewiring_prob - grid$rewiring_prob) < 1e-12) &&
    all(abs(d$extinction_threshold - grid$extinction_threshold) < 1e-12) &&
    all(d$nsim == nsim) && all(d$seed == seed + i * 100L + seq_len(nrow(grid))) &&
    all(d$input_version == "current_inputs") &&
    all(vapply(names(fingerprints)[-1], function(field) all(d[[field]] == fingerprints[[field]][i]), logical(1))) &&
    all(is.finite(as.matrix(d[c("random_mean", "random_sd")])))
}
run_plot <- function(i) {
  path <- file.path(per_plot, paste0(ids[i], "_auc.csv"))
  if (resume && file.exists(path)) {
    prior <- read.csv(path, stringsAsFactors = FALSE)
    if (!same_input(prior, i)) stop("Resume file does not match current inputs, parameters or seed: ", path)
    cat("Reused", ids[i], "after validation.\n"); flush.console()
    return(prior)
  }
  x <- inputs[[i]]
  rows <- lapply(seq_len(nrow(grid)), function(j) {
    setting_seed <- seed + i * 100L + j
    set.seed(setting_seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
    random <- replicate(nsim, calculate_robustness(x$matrix, x$biomass,
      rewiring_prob = grid$rewiring_prob[j], extinction_threshold = grid$extinction_threshold[j], random = TRUE))
    stopifnot(all(is.finite(random)))
    split_n <- floor(nsim / 2)
    data.frame(plot_id = ids[i], grid[j, ], random_mean = mean(random), random_sd = sd(random),
      random_mcse = sd(random) / sqrt(nsim), first_half_mean = mean(random[seq_len(split_n)]),
      second_half_mean = mean(random[(split_n + 1L):nsim]),
      nsim = nsim, seed = setting_seed,
      input_version = "current_inputs", fingerprints[i, -1, drop = FALSE])
  })
  d <- do.call(rbind, rows)
  stopifnot(same_input(d, i))
  write.csv(d, path, row.names = FALSE)
  cat("Completed", ids[i], "(", i, "/70).\n"); flush.console()
  d
}
started <- proc.time()[["elapsed"]]
if (workers > 1L && .Platform$OS.type != "windows") {
  results <- parallel::mclapply(seq_along(ids), run_plot, mc.cores = workers,
    mc.preschedule = FALSE, mc.set.seed = FALSE)
} else results <- lapply(seq_along(ids), run_plot)
if (any(vapply(results, inherits, logical(1), what = "try-error"))) stop("A worker failed; completed plot files retained for resume.")
simulation <- do.call(rbind, results)
combined <- file.path(output, "auc_simulation_summary.csv")
write.csv(simulation, combined, row.names = FALSE)
checked <- read.csv(combined, stringsAsFactors = FALSE)
stopifnot(nrow(checked) == 1750L,
  all(vapply(seq_along(ids), function(i) same_input(checked[checked$plot_id == ids[i], , drop = FALSE], i), logical(1))),
  all(checked$random_mean >= 0 & checked$random_mean <= 1), all(checked$random_sd >= 0))
summary <- aggregate(random_mean ~ plot_id + scenario, checked, mean)
summary$landscape_group <- unname(groups[summary$plot_id])
summary$nsim_per_setting <- nsim
summary$n_parameter_settings <- ifelse(summary$scenario == "fixed_rewiring", 14L, 11L)
summary$mcse <- vapply(seq_len(nrow(summary)), function(i) {
  d <- checked[checked$plot_id == summary$plot_id[i] & checked$scenario == summary$scenario[i], ]
  sqrt(sum(d$random_sd^2 / d$nsim)) / nrow(d)
}, numeric(1))
write.csv(summary, file.path(output, "plot_scenario_auc.csv"), row.names = FALSE)
write.csv(data.frame(plots = length(ids), settings = nrow(grid), repetitions = nsim,
  strategies = 1L, total_simulations = length(ids) * nrow(grid) * nsim,
  seed = seed, workers = workers, elapsed_seconds = proc.time()[["elapsed"]] - started),
  file.path(output, "timing.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(output, "session_info.txt"))
cat("Finished current-input original-algorithm simulations:\n", combined, "\n")
