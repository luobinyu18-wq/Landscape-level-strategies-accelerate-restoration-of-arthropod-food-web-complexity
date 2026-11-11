#!/usr/bin/env Rscript



suppressPackageStartupMessages({library(dplyr); library(tidyr)})
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L || length(args) > 2L ||
    (length(args) == 2L && !args[2] %in% c("--check", "--write"))) {
  stop("Supply the removal_comparison directory and optionally --check or --write.")
}
module <- normalizePath(args[1], mustWork = TRUE)
write_inputs <- length(args) == 2L && args[2] == "--write"
output_dir <- file.path(module, "original_ascending_lnrr", "inputs")
scenarios <- c("fixed_rewiring", "fixed_extinction")
sources <- c(fixed_rewiring = "fixed.rewiring_original.csv",
             fixed_extinction = "fixed.extinction_original.csv")
levels_group <- c("LH", "HH", "ED", "NG")
expected_group_n <- list(fixed_rewiring = c(LH = 25L, HH = 22L, ED = 9L, NG = 10L),
                         fixed_extinction = c(LH = 28L, HH = 22L, ED = 10L, NG = 10L))
prepared <- counts <- incomplete <- list()

for (scenario in scenarios) {
  raw <- read.csv(file.path(module, "inputs", sources[scenario]))
  stopifnot(all(c("plot.ID", "NO", "Treatment", "Value") %in% names(raw)),
            !anyNA(raw$plot.ID), all(nzchar(raw$plot.ID)),
            all(raw$NO %in% levels_group),
            all(raw$Treatment %in% c("Random", "Sorted")),
            all(is.finite(raw$Value)), all(raw$Value > 0))
  plot_group <- unique(raw[c("plot.ID", "NO")])
  stopifnot(!anyDuplicated(plot_group$plot.ID))
  raw$NO <- factor(raw$NO, levels = levels_group)
  raw$Treatment <- factor(raw$Treatment, levels = c("Random", "Sorted"))

  
  
  
  matched <- raw %>% group_by(plot.ID, NO, Treatment) %>%
    summarise(Value = mean(Value, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = Treatment, values_from = Value)
  missing_pair <- matched[is.na(matched$Random) | is.na(matched$Sorted), ]
  incomplete[[scenario]] <- data.frame(scenario = rep(scenario, nrow(missing_pair)),
                                       missing_pair)
  matched <- matched %>% filter(!is.na(Random), !is.na(Sorted)) %>%
    mutate(RR = Sorted / Random, lnRR = log(RR))
  stopifnot(!anyDuplicated(matched$plot.ID),
            nrow(matched) == sum(expected_group_n[[scenario]]),
            identical(as.integer(table(matched$NO)),
                      as.integer(expected_group_n[[scenario]])),
            all(is.finite(matched$lnRR)))

  path <- file.path(output_dir, paste0(scenario, "_original_model_data.csv"))
  if (file.exists(path)) {
    recorded <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
    stopifnot(identical(names(recorded), names(matched)),
              identical(recorded$plot.ID, as.character(matched$plot.ID)),
              identical(recorded$NO, as.character(matched$NO)))
    for (column in c("Random", "Sorted", "RR", "lnRR")) {
      stopifnot(isTRUE(all.equal(recorded[[column]], matched[[column]],
                                tolerance = 1e-12, check.attributes = FALSE)))
    }
  } else if (!write_inputs) {
    stop("Prepared input is missing: ", path, ". Use --write to create it.")
  }
  prepared[[scenario]] <- matched
  counts[[scenario]] <- as.data.frame(table(raw$plot.ID, raw$Treatment))
  names(counts[[scenario]]) <- c("plot.ID", "Treatment", "n_parameter_rows")
  counts[[scenario]]$scenario <- scenario
  cat(scenario, ":", nrow(matched), "complete plot pairs; IDs and group counts retained.\n")
}

if (write_inputs) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  for (scenario in scenarios) {
    write.csv(prepared[[scenario]],
              file.path(output_dir, paste0(scenario, "_original_model_data.csv")),
              row.names = FALSE)
  }
  write.csv(do.call(rbind, incomplete), file.path(output_dir, "incomplete_pairs.csv"),
            row.names = FALSE)
  write.csv(do.call(rbind, counts), file.path(output_dir, "parameter_row_counts.csv"),
            row.names = FALSE)
  cat("Prepared input CSVs written. No simulations, model fits or effect results were calculated.\n")
} else {
  cat("Read-only input check. No files were written and no model was fitted.\n")
}
