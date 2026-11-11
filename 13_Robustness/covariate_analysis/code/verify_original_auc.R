#!/usr/bin/env Rscript

full <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", full[grepl("^--file=", full)][1])
script <- gsub("~+~", " ", script, fixed = TRUE)
root <- normalizePath(file.path(dirname(script), ".."), mustWork = TRUE)
src <- dirname(root)
source(file.path(src, "code", "common.R"))
out <- file.path(root, "results", "original_auc")
d <- read.csv(file.path(out, "auc_simulation_summary.csv"), stringsAsFactors = FALSE)
s <- read.csv(file.path(out, "plot_scenario_auc.csv"), stringsAsFactors = FALSE)
fp <- input_fingerprints(src)
grid <- parameter_grid()
ids <- expected_plot_ids()
stopifnot(nrow(d) == 1750L, nrow(s) == 140L,
  setequal(d$plot_id, ids), setequal(s$plot_id, ids), all(d$nsim == 1000L),
  !anyDuplicated(paste(d$plot_id, d$scenario, d$parameter)),
  !anyDuplicated(paste(s$plot_id, s$scenario)), all(d$input_version == "current_inputs"),
  all(d$random_mean >= 0 & d$random_mean <= 1), all(d$random_sd >= 0))
checks <- list()
record <- function(check, n, max_error = 0) {
  checks[[length(checks) + 1L]] <<- data.frame(check = check, n = n, max_absolute_error = max_error, passed = TRUE)
}
for (field in names(fp)[-1]) {
  stopifnot(identical(d[[field]], fp[[field]][match(d$plot_id, fp$plot_id)]))
  record(paste0("current_", field), nrow(d))
}
for (id in ids) {
  z <- d[d$plot_id == id, ]
  stopifnot(identical(z$scenario, grid$scenario), max(abs(z$parameter - grid$parameter)) < 1e-12,
    max(abs(z$rewiring_prob - grid$rewiring_prob)) < 1e-12,
    max(abs(z$extinction_threshold - grid$extinction_threshold)) < 1e-12)
}
record("original_parameter_grid", length(ids))
err <- max(abs(d$random_mcse - d$random_sd / sqrt(d$nsim)))
stopifnot(err < 1e-12)
record("setting_MCSE", nrow(d), err)
for (i in seq_len(nrow(s))) {
  z <- d[d$plot_id == s$plot_id[i] & d$scenario == s$scenario[i], ]
  stopifnot(nrow(z) == s$n_parameter_settings[i])
  e <- max(abs(c(mean(z$random_mean) - s$random_mean[i],
    sqrt(sum(z$random_sd^2 / z$nsim)) / nrow(z) - s$mcse[i])))
  stopifnot(e < 1e-12)
}
record("scenario_means_and_MCSE", nrow(s))
f <- load_robustness_function(src)
x <- load_plot(src, "AG-5")
for (j in c(1L, 25L)) {
  z <- d[d$plot_id == "AG-5", ][j, ]
  set.seed(z$seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  values <- replicate(1000L, f(x$matrix, x$biomass,
    rewiring_prob = z$rewiring_prob, extinction_threshold = z$extinction_threshold, random = TRUE))
  e <- max(abs(c(mean(values) - z$random_mean, sd(values) - z$random_sd,
    mean(values[1:500]) - z$first_half_mean, mean(values[501:1000]) - z$second_half_mean)))
  stopifnot(e < 1e-12)
  record(paste0("source_algorithm_AG5_setting_", j), 1000L, e)
}
validation <- file.path(root, "results/diagnostics")
dir.create(validation, recursive = TRUE, showWarnings = FALSE)
write.csv(do.call(rbind, checks), file.path(validation, "original_auc_reproducibility.csv"), row.names = FALSE)
precision <- aggregate(cbind(first_half_mean, second_half_mean) ~ plot_id + scenario, d, mean)
precision$half_difference <- precision$first_half_mean - precision$second_half_mean
precision$full_mean_mcse <- s$mcse[match(paste(precision$plot_id, precision$scenario), paste(s$plot_id, s$scenario))]
write.csv(precision, file.path(validation, "original_auc_split_half_precision.csv"), row.names = FALSE)
cat("Original AUC source, grid, scenario aggregation and exact-function spot checks all passed.\n")
cat("Scenario mean MCSE range:", range(s$mcse), "\n")
cat("Absolute scenario split-half difference range:", range(abs(precision$half_difference)), "\n")
