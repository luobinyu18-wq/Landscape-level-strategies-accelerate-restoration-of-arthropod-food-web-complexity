
require_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install the documented packages first: ", paste(missing, collapse = ", "))
}

structural_variables <- c("SCC.size", "Directed.connectance", "Canopy.complexity",
                         "Modularity", "Nestedness", "Soil.complexity")
robustness_variables <- c("AUC", "Error.sensitivity", "Attack.sensitivity")
attribute_variables <- c("SCC.size", "AUC", "Error.sensitivity", "Attack.sensitivity",
  "Directed.connectance", "Modularity", "Nestedness", "Pollination", "PestC",
  "Canopy", "Canopy.complexity", "Soil", "Soil.complexity", "Decomposition",
  "Fungi_channel", "Bacteria_channel")
attribute_labels <- c("SCC.size" = "SCC size", "Directed.connectance" = "Directed connectance",
  "Canopy.complexity" = "Canopy web interactions", "Soil.complexity" = "Ground-active web interactions",
  "Modularity" = "Modularity", "Nestedness" = "Nestedness", "AUC" = "Area under curve",
  "Error.sensitivity" = "Error sensitivity", "Attack.sensitivity" = "Attack sensitivity")

read_extended_input <- function(input_dir, name, required) {
  path <- file.path(input_dir, name)
  if (!file.exists(path)) stop("Missing input: ", path)
  dat <- read.csv(path, stringsAsFactors = FALSE, check.names = TRUE)
  missing <- setdiff(required, names(dat))
  if (length(missing)) stop(name, " is missing columns: ", paste(missing, collapse = ", "))
  dat
}

check_numeric <- function(dat, columns, allow_na = FALSE) {
  for (column in columns) {
    x <- dat[[column]]
    if (!is.numeric(x)) stop("Column must be numeric: ", column)
    if (any(!is.finite(x) & !(allow_na & is.na(x)))) stop("Invalid values in ", column)
  }
  invisible(TRUE)
}

minmax_extended <- function(x) {
  r <- range(x, na.rm = TRUE)
  if (!all(is.finite(r))) stop("Cannot normalize an entirely missing variable.")
  if (diff(r) == 0) return(ifelse(is.na(x), NA_real_, 0.5))
  (x - r[1]) / diff(r)
}

validate_extended_inputs <- function(input_dir) {
  dat <- read_extended_input(input_dir, "Heterogeneity.csv",
    c("Age", "All", "Nature", "Shrub", "River", "Block", attribute_variables))
  check_numeric(dat, c("Age", "All", "Nature", "Shrub", "River", attribute_variables))
  stopifnot(nrow(dat) == 50L, !anyNA(dat$Block), length(unique(dat$Block)) == 6L)
  for (column in c("All", attribute_variables))
    if (sd(dat[[column]]) <= 0) stop("Cannot standardize a constant variable: ", column)
  taxonomy <- read_extended_input(input_dir, "Taxon-orders.csv", c("Taxon_ID", "Taxon_name", "Order"))
  stopifnot(!anyDuplicated(taxonomy$Taxon_ID), !anyNA(taxonomy$Order))
  plants <- read_extended_input(input_dir, "Herbivore-Plant.csv", c("Hetbivore", "Plant"))
  check_numeric(plants, "Plant")
  abundance <- read_extended_input(input_dir, "Taxa-Abundance.csv", c("Taxa", "Abundance"))
  check_numeric(abundance, "Abundance", allow_na = TRUE)
  stopifnot(all(plants$Plant >= 0),
            all(abundance$Abundance >= 0, na.rm = TRUE))
  cat("Inputs checked: 50 restored plots, six counties, 16 attributes, and supporting figure tables.\n")
  invisible(dat)
}

save_extended_plot <- function(plot, output_dir, name, width, height) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  for (ext in c("pdf", "png")) ggplot2::ggsave(file.path(output_dir, paste0(name, ".", ext)),
    plot = plot, width = width, height = height, units = "in", dpi = 300)
}
