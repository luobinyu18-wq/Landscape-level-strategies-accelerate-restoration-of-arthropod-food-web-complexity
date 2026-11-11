
package_root <- function() {
  arguments <- commandArgs(trailingOnly = FALSE)
  script <- sub("^--file=", "", arguments[grepl("^--file=", arguments)][1])
  script <- gsub("~+~", " ", script, fixed = TRUE)
  normalizePath(file.path(dirname(script), ".."), mustWork = TRUE)
}
option_value <- function(arguments, name, default) {
  prefix <- paste0("--", name, "=")
  found <- arguments[startsWith(arguments, prefix)]
  if (length(found) > 1L) stop("Duplicate option: ", name)
  if (length(found)) substring(found, nchar(prefix) + 1L) else default
}
expected_plot_ids <- function() c(paste0("AG-", 1:50), paste0("ED-", 1:10), paste0("NG-", 1:10))
parameter_grid <- function() {
  rbind(data.frame(scenario = "fixed_rewiring", parameter = seq(.10, .75, .05),
    rewiring_prob = .5, extinction_threshold = seq(.10, .75, .05)),
    data.frame(scenario = "fixed_extinction", parameter = seq(0, 1, .1),
      rewiring_prob = seq(0, 1, .1), extinction_threshold = .5))
}
metadata_path <- function(root) file.path(dirname(root), "01_Primary_recovery", "sources", "plot_metadata.csv")
plot_groups <- function(root) {
  path <- metadata_path(root)
  if (!file.exists(path)) stop("Missing ../01_Primary_recovery/sources/plot_metadata.csv.")
  metadata <- read.csv(path, stringsAsFactors = FALSE)
  stopifnot(all(c("plot_id", "landscape") %in% names(metadata)),
    nrow(metadata) == 50L, !anyDuplicated(metadata$plot_id),
    setequal(metadata$plot_id, paste0("AG-", 1:50)),
    all(metadata$landscape %in% c("high", "low")),
    sum(metadata$landscape == "high") == 22L, sum(metadata$landscape == "low") == 28L)
  groups <- c(setNames(ifelse(metadata$landscape == "high", "HH", "LH"), metadata$plot_id),
    setNames(rep("ED", 10L), paste0("ED-", 1:10)),
    setNames(rep("NG", 10L), paste0("NG-", 1:10)))
  groups[expected_plot_ids()]
}
load_robustness_function <- function(root) {
  scope <- new.env(parent = baseenv())
  scope$runif <- stats::runif
  sys.source(file.path(root, "code", "calculate_robustness.R"), envir = scope)
  stopifnot(is.function(scope$calculate_robustness))
  scope$calculate_robustness
}
load_plot <- function(root, plot) {
  folder <- file.path(root, "inputs", "archived_simulation")
  
  matrix <- as.matrix(read.csv(file.path(folder, paste0(plot, "-matrix_Adjacency.csv")), row.names = 1))
  biomass <- read.csv(file.path(folder, paste0(plot, "-Abundance.csv")), row.names = 1)
  stopifnot("Biomass" %in% names(biomass), is.numeric(biomass$Biomass),
    is.numeric(matrix), nrow(matrix) > 0L, ncol(matrix) > 0L,
    all(is.finite(matrix)), all(matrix >= 0),
    !anyDuplicated(rownames(matrix)), !anyDuplicated(colnames(matrix)),
    !anyDuplicated(rownames(biomass)), all(rownames(matrix) %in% rownames(biomass)))
  aligned <- as.numeric(biomass[rownames(matrix), "Biomass"])
  stopifnot(length(aligned) == nrow(matrix), all(is.finite(aligned)), all(aligned >= 0))
  list(matrix = matrix, biomass = aligned, source = biomass)
}
input_fingerprints <- function(root) {
  plots <- expected_plot_ids()
  folder <- file.path(root, "inputs", "archived_simulation")
  data.frame(plot_id = plots,
    matrix_md5 = unname(tools::md5sum(file.path(folder, paste0(plots, "-matrix_Adjacency.csv")))),
    biomass_md5 = unname(tools::md5sum(file.path(folder, paste0(plots, "-Abundance.csv")))),
    algorithm_md5 = unname(tools::md5sum(file.path(root, "code", "calculate_robustness.R"))),
    metadata_md5 = unname(tools::md5sum(metadata_path(root))), stringsAsFactors = FALSE)
}
validate_simulation <- function(root, path, minimum_nsim = 1000L) {
  if (!file.exists(path)) stop("No simulation output for the current inputs. First run code/run_original_auc.R --simulate (default: 1000 repetitions). No effect-size files were generated.")
  d <- read.csv(path, stringsAsFactors = FALSE)
  required <- c("plot_id", "scenario", "parameter", "rewiring_prob", "extinction_threshold",
    "random_mean", "random_sd", "sorted_mean", "sorted_sd", "nsim", "seed",
    "input_version", "matrix_md5", "biomass_md5", "algorithm_md5", "metadata_md5")
  if (!all(required %in% names(d))) stop("Simulation output lacks current-input provenance or required summary columns.")
  plots <- expected_plot_ids()
  grid <- parameter_grid()
  stopifnot(nrow(d) == length(plots) * nrow(grid), setequal(d$plot_id, plots),
    all(d$input_version == "current_inputs"), all(is.finite(d$nsim)),
    all(d$nsim == as.integer(d$nsim)), length(unique(d$nsim)) == 1L)
  if (unique(d$nsim) < minimum_nsim) stop("Simulation has fewer than ", minimum_nsim,
    " repetitions per strategy and parameter. Smoke-test output cannot be used for formal effect-size estimation.")
  stopifnot(all(is.finite(d$random_mean)), all(is.finite(d$sorted_mean)),
    all(d$random_mean > 0 & d$random_mean <= 1), all(d$sorted_mean > 0 & d$sorted_mean <= 1),
    all(is.finite(d$random_sd)), all(is.finite(d$sorted_sd)),
    all(d$random_sd >= 0), all(d$sorted_sd >= 0),
    all(is.finite(d$seed)), all(d$seed == as.integer(d$seed)), all(d$seed >= 0))
  fingerprints <- input_fingerprints(root)
  for (field in c("matrix_md5", "biomass_md5", "algorithm_md5", "metadata_md5")) {
    expected <- fingerprints[[field]][match(d$plot_id, fingerprints$plot_id)]
    if (anyNA(expected) || !identical(d[[field]], expected)) stop("Simulation does not match current inputs: ", field)
  }
  for (plot in plots) {
    rows <- d[d$plot_id == plot, , drop = FALSE]
    stopifnot(nrow(rows) == nrow(grid))
    for (j in seq_len(nrow(grid))) {
      selected <- rows$scenario == grid$scenario[j] & abs(rows$parameter - grid$parameter[j]) < 1e-12
      stopifnot(sum(selected) == 1L,
        abs(rows$rewiring_prob[selected] - grid$rewiring_prob[j]) < 1e-12,
        abs(rows$extinction_threshold[selected] - grid$extinction_threshold[j]) < 1e-12)
    }
  }
  d
}
