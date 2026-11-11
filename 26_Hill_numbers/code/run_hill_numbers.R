



args_all <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args_all, value = TRUE)
stopifnot(length(script_arg) == 1L)
script_path <- gsub("~+~", " ", sub("^--file=", "", script_arg), fixed = TRUE)
root <- dirname(dirname(normalizePath(script_path, mustWork = TRUE)))
args <- commandArgs(trailingOnly = TRUE)
if (any(!args %in% c("--check", "--run")) ||
    all(c("--check", "--run") %in% args)) {
  stop("Use either --check (default) or --run.")
}
run_analysis <- "--run" %in% args
output <- file.path(root, "results", "current")

source_file <- file.path(dirname(root), "00_Raw_arthropods", "data",
                         "Arthropod_abundance_body_length.csv")


abundance <- read.csv(source_file, check.names = FALSE, colClasses = "character",
                      na.strings = character(), fileEncoding = "UTF-8-BOM")
stopifnot(nrow(abundance) == 503L, ncol(abundance) == 142L,
          !anyDuplicated(names(abundance)),
          identical(names(abundance)[1:2],
                    c("Taxon name", "Taxon_ID")))
as_abundance <- function(column) {
  values <- trimws(abundance[[column]])
  
  
  values[values == ""] <- "0"
  numeric_values <- suppressWarnings(as.numeric(values))
  if (anyNA(numeric_values) || any(!is.finite(numeric_values)) ||
      any(numeric_values < 0)) {
    stop("Invalid abundance in source column ", column, ".")
  }
  numeric_values
}
total_columns <- grep("^(AG|NG|ED)-[0-9]+_Total$", names(abundance), value = TRUE)
plot_ids <- sub("_Total$", "", total_columns)
expected <- c(paste0("AG-", 1:50), paste0("NG-", 1:10), paste0("ED-", 1:10))
stopifnot(length(plot_ids) == 70L, !anyDuplicated(plot_ids),
          setequal(plot_ids, expected))


paired_columns <- as.vector(rbind(total_columns,
                                 paste0(plot_ids, "_Mean_body_length_mm")))
stopifnot(identical(names(abundance)[-(1:2)], paired_columns))
x <- vapply(total_columns, as_abundance, numeric(503L))
stopifnot(is.numeric(x), all(is.finite(x)), all(x >= 0))
colnames(x) <- plot_ids
x <- x[, expected, drop = FALSE]


abundance_md5 <- function(ids, counts) {
  lines <- c(paste(c("Taxon_ID", colnames(counts)), collapse = ","),
             paste(ids, apply(counts, 1L, paste, collapse = ","), sep = ","))
  path <- tempfile()
  on.exit(unlink(path))
  writeBin(charToRaw(paste0(paste(lines, collapse = "\n"), "\n")), path)
  unname(tools::md5sum(path))
}

fractional <- which(abs(x - round(x)) > 1e-10, arr.ind = TRUE)
if (nrow(fractional)) {
  issues <- data.frame(source_data_row = fractional[, 1],
                       plot_id = colnames(x)[fractional[, 2]],
                       value = x[fractional], row.names = NULL)
  print(issues)
  stop("Resolve non-integer abundance values before analysis; values are not rounded.")
}

result_columns <- c("Assemblage", "Diversity", "Observed", "Estimator", "s.e.", "LCL", "UCL")
q_labels <- c("Species richness" = 0L, "Species Richness" = 0L,
              "Shannon diversity" = 1L, "Simpson diversity" = 2L)
validate_results <- function(d, required_plots) {
  stopifnot(identical(names(d), result_columns))
  for (nm in result_columns[-(1:2)]) {
    stopifnot(is.numeric(d[[nm]]), all(is.finite(d[[nm]])), all(d[[nm]] >= 0))
  }
  q <- unname(q_labels[d$Diversity])
  key <- paste(d$Assemblage, q, sep = ":")
  stopifnot(!anyNA(q), !anyDuplicated(key), nrow(d) == 3L * length(required_plots),
            setequal(d$Assemblage, required_plots),
            setequal(key, as.vector(outer(required_plots, 0:2, paste, sep = ":"))),
            all(d$LCL <= d$Estimator), all(d$Estimator <= d$UCL))
  key
}
read_results <- function(path, required_plots) {
  if (!file.exists(path)) stop("Missing current result file: ", path, "; run --run to regenerate.")
  d <- read.csv(path, check.names = FALSE, stringsAsFactors = FALSE)
  validate_results(d, required_plots)
  d
}
check_current <- function() {
  settings_file <- file.path(output, "analysis_settings.txt")
  if (!file.exists(settings_file)) stop("Missing current analysis settings; run --run to regenerate.")
  settings <- readLines(settings_file, warn = FALSE)
  md5_line <- grep("^abundance_md5=", settings, value = TRUE)
  stopifnot(length(md5_line) == 1L)
  if (!identical(sub("^abundance_md5=", "", md5_line), abundance_md5(abundance$Taxon_ID, x))) {
    stop("Current results were generated from a different abundance input; run --run to update.")
  }
  current <- read_results(file.path(output, "hill_observed_asymptotic.csv"), expected)
  ag <- read_results(file.path(root, "data", "Hill-result-gama-AG.csv"), paste0("AG-", 1:50))
  controls <- read_results(file.path(root, "data", "Hill-result-gama-NG-ED.csv"),
                           c(paste0("NG-", 1:10), paste0("ED-", 1:10)))
  combined <- rbind(ag, controls)
  current_key <- validate_results(current, expected)
  combined_key <- validate_results(combined, expected)
  combined <- combined[match(current_key, combined_key), ]
  for (nm in result_columns[-(1:2)]) {
    if (!isTRUE(all.equal(current[[nm]], combined[[nm]], tolerance = 1e-12,
                          check.attributes = FALSE))) {
      stop("Saved data table does not match results/current for ", nm, ".")
    }
  }
  cat("Current results: 210 rows, 70 plots, q = 0, 1, 2.\n")
  cat("Input checksum and saved result tables match results/current.\n")
}
cat("Input selection: 503 taxonomic rows x 70 plots; paired body lengths are excluded.\n")
cat("Existing ground-sample abundance conversion is retained.\n")
if (!run_analysis) {
  check_current()
  cat("Validation only: no estimates, intervals or figures recalculated.\n")
  quit(save = "no", status = 0L)
}

for (pkg in c("iNEXT", "ggplot2", "patchwork", "ragg")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Install ", pkg, " before running the analysis.")
}
plot_script <- file.path(root, "code", "plot_hill_numbers.R")
if (!file.exists(plot_script)) stop("Missing plotting script: ", plot_script)


set.seed(20260923)
fit <- iNEXT::iNEXT(as.data.frame(x), q = c(0, 1, 2), datatype = "abundance",
                    endpoint = NULL, knots = 40, se = TRUE, conf = 0.95, nboot = 50)
invisible(validate_results(fit$AsyEst, expected))
stopifnot(nrow(fit$DataInfo) == 70L, all(is.finite(fit$DataInfo$SC)),
          all(fit$DataInfo$SC >= 0), all(fit$DataInfo$SC <= 1))


dir.create(dirname(output), recursive = TRUE, showWarnings = FALSE)
staging <- tempfile(".pending_", tmpdir = dirname(output))
dir.create(staging)
write.csv(fit$DataInfo, file.path(staging, "sample_coverage.csv"), row.names = FALSE)
write.csv(fit$AsyEst, file.path(staging, "hill_observed_asymptotic.csv"), row.names = FALSE)
write.csv(fit$iNextEst$size_based, file.path(staging, "size_based_estimates.csv"), row.names = FALSE)
write.csv(fit$iNextEst$coverage_based, file.path(staging, "coverage_based_estimates.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(staging, "sessionInfo.txt"))
writeLines(c("seed=20260923", "q=0,1,2", "datatype=abundance", "endpoint=2*n (iNEXT default)",
             "knots=40", "nboot=50", "confidence=0.95",
             paste0("abundance_md5=", abundance_md5(abundance$Taxon_ID, x))),
           file.path(staging, "analysis_settings.txt"))
previous <- NULL
if (dir.exists(output)) {
  previous <- tempfile(".previous_current_", tmpdir = dirname(output))
  if (!file.rename(output, previous)) stop("Could not stage the previous current results.")
}
if (!file.rename(staging, output)) {
  if (!is.null(previous)) file.rename(previous, output)
  stop("Could not publish the completed current results.")
}
dir.create(file.path(root, "data"), recursive = TRUE, showWarnings = FALSE)
write.csv(fit$AsyEst[grepl("^AG-", fit$AsyEst$Assemblage), result_columns],
           file.path(root, "data", "Hill-result-gama-AG.csv"), row.names = FALSE)
write.csv(fit$AsyEst[grepl("^(NG|ED)-", fit$AsyEst$Assemblage), result_columns],
           file.path(root, "data", "Hill-result-gama-NG-ED.csv"), row.names = FALSE)
check_current()
if (!is.null(previous)) unlink(previous, recursive = TRUE)

status <- system2(file.path(R.home("bin"), "Rscript"), shQuote(plot_script))
if (!identical(status, 0L)) stop("Hill analysis completed, but figure generation failed.")
cat("Current Hill analysis, Supplementary Figure 3 and regression summaries updated.\n")
