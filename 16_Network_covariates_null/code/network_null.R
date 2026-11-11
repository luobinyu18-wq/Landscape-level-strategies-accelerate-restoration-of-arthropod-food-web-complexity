


suppressPackageStartupMessages({library(igraph); library(vegan)})
arguments <- commandArgs(trailingOnly = TRUE)
arg_value <- function(name, default) {
  prefix <- paste0("--", name, "=")
  hit <- arguments[startsWith(arguments, prefix)]
  if (length(hit) > 1L) stop("Duplicate option: ", name)
  if (length(hit)) substring(hit, nchar(prefix) + 1L) else default
}
script <- sub("^--file=", "", commandArgs()[grepl("^--file=", commandArgs())][1])
script <- gsub("~+~", " ", script, fixed = TRUE)
root <- normalizePath(file.path(dirname(script), ".."))
latest <- dirname(root)
source_root <- file.path(latest, "13_Robustness")
input_root <- file.path(source_root, "inputs/archived_simulation")
trait_file <- file.path(latest, "09_Food_web_resolution/inputs/plot_guild_inputs.csv")
draws <- as.integer(arg_value("draws", "99"))
seed <- as.integer(arg_value("seed", "20260924"))
phase <- arg_value("phase", "pilot")
stopifnot(is.finite(draws), draws > 1L, is.finite(seed), phase %in% c("pilot", "formal"))
for (folder in c("results", "results/diagnostics", "inputs/runtime_metadata")) dir.create(file.path(root, folder), recursive = TRUE, showWarnings = FALSE)
write_table <- function(x, folder, name) write.csv(x, file.path(root, folder, name), row.names = FALSE, na = "NA")
plot_ids <- c(paste0("AG-", 1:50), paste0("ED-", 1:10), paste0("NG-", 1:10))
trait <- read.csv(trait_file, check.names = FALSE, stringsAsFactors = FALSE)
traits_needed <- c("Fa", "above", "epi", "hemi", "eu")
is_basal <- function(x) startsWith(x, "Resources:")

read_plot <- function(plot_id) {
  matrix_path <- file.path(input_root, paste0(plot_id, "-matrix_Adjacency.csv"))
  biomass_path <- file.path(input_root, paste0(plot_id, "-Abundance.csv"))
  w <- as.matrix(read.csv(matrix_path, row.names = 1, check.names = FALSE))
  b <- read.csv(biomass_path, row.names = 1, check.names = FALSE)
  stopifnot(is.numeric(w), all(is.finite(w)), all(w >= 0), !anyDuplicated(rownames(w)),
    !anyDuplicated(colnames(w)), !anyDuplicated(rownames(b)), all(rownames(w) %in% rownames(b)),
    all(colnames(w) %in% rownames(w)))
  
  
  stopifnot(all(w[, is_basal(colnames(w)), drop = FALSE] == 0))
  biomass <- setNames(b[rownames(w), "Biomass"], rownames(w))
  stopifnot(all(is.finite(biomass)), all(biomass >= 0))
  node_names <- rownames(w)
  square <- matrix(0, length(node_names), length(node_names), dimnames = list(node_names, node_names))
  square[, colnames(w)] <- w
  consumers <- node_names[!is_basal(node_names)]
  stopifnot(setequal(consumers, colnames(w)[!is_basal(colnames(w))]))
  self <- row(square) == col(square)
  t <- trait[trait$plot == plot_id & trait$role == "consumer", ]
  stopifnot(!anyDuplicated(t$Group))
  match_rows <- match(consumers, t$Group)
  matched <- t[match_rows, , drop = FALSE]
  missing <- consumers[is.na(match_rows)]
  broad <- matrix(FALSE, nrow(square), ncol(square), dimnames = dimnames(square))
  if (!length(missing) && all(is.finite(as.matrix(matched[, traits_needed])))) {
    strata <- as.matrix(matched[, c("above", "epi", "hemi", "eu")]) > 0
    overlap <- tcrossprod(strata * 1) > 0
    allowed <- sweep(overlap, 2, matched$Fa > 0, "&")
    broad[consumers, consumers] <- allowed
    diag(broad) <- FALSE
  }
  list(plot_id = plot_id, w = square, original_rectangular = w, biomass = biomass,
    consumers = consumers, basal = node_names[is_basal(node_names)], self = self,
    broad = broad, missing_traits = missing,
    matrix_md5 = unname(tools::md5sum(matrix_path)), biomass_md5 = unname(tools::md5sum(biomass_path)))
}

network_metrics <- function(w, consumers, biomass, metric_seed = 39129L) {
  binary <- w > 0
  diag(binary) <- FALSE
  g <- igraph::graph_from_adjacency_matrix(binary, mode = "directed", diag = FALSE)
  largest <- max(igraph::components(g, mode = "strong")$csize)
  undirected <- igraph::as_undirected(g, mode = "collapse")
  
  
  rng_exists <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (rng_exists) old_rng <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({if (rng_exists) assign(".Random.seed", old_rng, envir = .GlobalEnv)
           else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
             rm(".Random.seed", envir = .GlobalEnv)}, add = TRUE)
  set.seed(metric_seed)
  q <- if (igraph::ecount(undirected)) max(replicate(20L,
    igraph::modularity(igraph::cluster_louvain(undirected)))) else NA_real_
  nodf <- if (sum(binary)) unname(vegan::nestednodf(binary, order = TRUE,
    weighted = FALSE)$statistic["NODF"]) else NA_real_
  c(consumer_nodes = length(consumers), basal_nodes = nrow(w) - length(consumers),
    total_nodes = nrow(w), directed_links = sum(binary),
    connectance = sum(binary) / (nrow(w) * (nrow(w) - 1)), largest_SCC = largest,
    SCC_proportion = largest / nrow(w), undirected_modularity = q, NODF = nodf,
    self_links = sum(diag(w) > 0), total_consumer_biomass = sum(biomass[consumers]))
}

plots <- setNames(lapply(plot_ids, read_plot), plot_ids)
all_consumers <- sort(unique(unlist(lapply(plots, `[[`, "consumers"))))
metaweb <- matrix(FALSE, length(all_consumers), length(all_consumers),
  dimnames = list(all_consumers, all_consumers))
for (p in plots) metaweb[p$consumers, p$consumers] <-
  metaweb[p$consumers, p$consumers] | (p$w[p$consumers, p$consumers] > 0)
diag(metaweb) <- FALSE
input_metrics <- lapply(plots, function(p) data.frame(plot_id = p$plot_id,
  as.list(network_metrics(p$w, p$consumers, p$biomass)), check.names = FALSE))
observed <- do.call(rbind, input_metrics)
rownames(observed) <- NULL
write_table(observed, "results", "network_metrics.csv")

definitions <- data.frame(field = c("edge_direction", "node_count", "basal_nodes", "binary_edges",
  "self_links", "connectance", "largest_SCC", "SCC_proportion", "undirected_modularity", "NODF",
  "biomass", "null_randomized_block", "null_fixed_blocks", "null_sampling"),
  definition = c("Resource or prey rows to consumer columns; basal consumer columns are zero-padded for square topology.",
    "All current matrix row labels are retained, including zero-degree rows; consumer_nodes excludes Resources: labels.",
    "All Resources: rows are retained, whether or not they have nonzero edges.",
    "A positive current input weight defines an edge; self-links are excluded from all topology metrics.",
    "Number of positive diagonal input weights; these weights are retained exactly in every null matrix.",
    "Number of directed nonself edges divided by total_nodes times (total_nodes minus one).",
    "Number of nodes in the largest strongly connected component of the directed nonself network.",
    "largest_SCC divided by total_nodes.",
    "Maximum unweighted Louvain modularity over 20 reproducible starts after collapsing reciprocal edges.",
    "vegan nestednodf on the square binary nonself matrix with order=TRUE and weighted=FALSE.",
    "Biomass from the current *-Abundance.csv files, not measured individual abundance.",
    "Nonself consumer-resource pairs among animal consumers; each consumer retains its number and multiset of positive animal-prey weights.",
    "Basal resource edges, self-links, node identities and biomasses, and consumer column-weight sums.",
    "Uniform sampling without replacement of eligible prey for each consumer, followed by a random permutation of its original positive weights. No weighting by individual abundance."))
write_table(definitions, "results/diagnostics", "null_metric_definitions.csv")

forbidden <- list()
for (p in plots) {
  animal <- matrix(FALSE, nrow(p$w), ncol(p$w), dimnames = dimnames(p$w))
  animal[p$consumers, p$consumers] <- TRUE
  diag(animal) <- FALSE
  ii <- which((p$w > 0) & animal & !p$broad, arr.ind = TRUE)
  if (nrow(ii)) forbidden[[length(forbidden) + 1L]] <- data.frame(plot_id = p$plot_id,
    prey = rownames(p$w)[ii[, 1]], consumer = colnames(p$w)[ii[, 2]], weight = p$w[ii],
    missing_traits = paste(p$missing_traits, collapse = ";"))
}
forbidden_table <- if (length(forbidden)) do.call(rbind, forbidden) else
  data.frame(plot_id = character(), prey = character(), consumer = character(),
    weight = numeric(), missing_traits = character())
write_table(forbidden_table, "results/diagnostics", "null_baseline_edges_outside_broad_traits.csv")
missing_table <- do.call(rbind, lapply(plots, function(p) data.frame(plot_id = p$plot_id,
  missing_trait_nodes = paste(p$missing_traits, collapse = ";"), n_missing = length(p$missing_traits))))
write_table(missing_table, "results/diagnostics", "null_trait_matching.csv")



mask_kind <- if (nrow(forbidden_table) || any(missing_table$n_missing)) "regional_metaweb" else "broad_traits"
for (id in plot_ids) {
  p <- plots[[id]]
  if (mask_kind == "broad_traits") p$allowed <- p$broad else {
    p$allowed <- matrix(FALSE, nrow(p$w), ncol(p$w), dimnames = dimnames(p$w))
    p$allowed[p$consumers, p$consumers] <- metaweb[p$consumers, p$consumers]
  }
  for (consumer in p$consumers) {
    observed_prey <- p$consumers[p$consumers != consumer & p$w[p$consumers, consumer] > 0]
    stopifnot(all(p$allowed[observed_prey, consumer]))
  }
  plots[[id]] <- p
}
support_rows <- lapply(plots, function(p) {
  do.call(rbind, lapply(p$consumers, function(consumer) {
    original <- p$consumers[p$consumers != consumer & p$w[p$consumers, consumer] > 0]
    candidates <- rownames(p$allowed)[p$allowed[, consumer]]
    data.frame(plot_id = p$plot_id, consumer = consumer, mask = mask_kind,
      observed_animal_degree = length(original), eligible_prey = length(candidates),
      log_number_of_choices = lchoose(length(candidates), length(original)),
      can_change_topology = length(original) > 0L && length(candidates) > length(original))
  }))
})
support <- do.call(rbind, support_rows)
write_table(support, "results/diagnostics", "null_support_by_consumer.csv")
support_definition <- data.frame(mask = mask_kind, rule = if (mask_kind == "broad_traits")
  "A consumer has Fa > 0 and shares at least one positive above/epi/hemi/eu trait with the animal prey; self-links excluded. Detailed body-size and defence scores are not hard constraints."
  else "Animal prey-consumer pairs are eligible only if their positive nonself connection occurs in at least one of the 70 current plot matrices; local nodes must be present. Self-links excluded.",
  baseline_outside_broad_traits = nrow(forbidden_table), trait_file_md5 = unname(tools::md5sum(trait_file)))
write_table(support_definition, "results/diagnostics", "null_support_definition.csv")
write_table(do.call(rbind, lapply(plots, function(p) data.frame(plot_id = p$plot_id,
  matrix_md5 = p$matrix_md5, biomass_md5 = p$biomass_md5))), "inputs/runtime_metadata", "null_input_fingerprints.csv")
cat("Observed metrics saved for", nrow(observed), "plots. Null support:", mask_kind, "\n")
if ("--metrics-only" %in% arguments) quit(save = "no", status = 0)

randomize_network <- function(p) {
  w <- p$w
  for (consumer in p$consumers) {
    candidates <- which(p$allowed[, consumer])
    original_prey <- which(!is_basal(rownames(w)) & rownames(w) != consumer & p$w[, consumer] > 0)
    weights <- p$w[original_prey, consumer]
    w[original_prey, consumer] <- 0
    if (length(weights)) {
      chosen <- candidates[sample.int(length(candidates), length(weights), replace = FALSE)]
      w[chosen, consumer] <- weights[sample.int(length(weights), length(weights))]
    }
  }
  w
}

null_rows <- list(); validations <- list(); null_matrices <- list()
started <- proc.time()[["elapsed"]]
for (index in seq_along(plots)) {
  p <- plots[[index]]
  set.seed(seed + index * 100003L)
  simulation <- vector("list", draws)
  topology_keys <- character(draws)
  
  representative <- list()
  max_column_error <- 0; max_weight_error <- 0; max_basal_error <- 0; max_self_error <- 0
  topology_differences <- integer(draws)
  for (iteration in seq_len(draws)) {
    w <- randomize_network(p)
    max_column_error <- max(max_column_error, abs(colSums(w) - colSums(p$w)))
    max_basal_error <- max(max_basal_error, abs(w[p$basal, , drop = FALSE] - p$w[p$basal, , drop = FALSE]))
    max_self_error <- max(max_self_error, abs(diag(w) - diag(p$w)))
    for (consumer in p$consumers) {
      ix <- p$consumers[p$consumers != consumer]
      max_weight_error <- max(max_weight_error,
        abs(sort(w[ix, consumer]) - sort(p$w[ix, consumer])))
    }
    bin <- w > 0; diag(bin) <- FALSE
    bin_original <- p$w > 0; diag(bin_original) <- FALSE
    stopifnot(sum(bin) == sum(bin_original), max_column_error < 1e-12,
      max_weight_error == 0, max_basal_error == 0, max_self_error == 0,
      all((w[p$consumers, p$consumers] > 0)[!diag(TRUE, length(p$consumers))] <=
        p$allowed[p$consumers, p$consumers][!diag(TRUE, length(p$consumers))]))
    topology_keys[iteration] <- paste(which(bin), collapse = ",")
    topology_differences[iteration] <- sum(bin != bin_original)
    values <- network_metrics(w, p$consumers, p$biomass)
    simulation[[iteration]] <- data.frame(plot_id = p$plot_id, iteration = iteration,
      as.list(values), check.names = FALSE)
    if (iteration <= 3L) representative[[iteration]] <- w
  }
  sim <- do.call(rbind, simulation)
  null_rows[[index]] <- sim
  null_matrices[[p$plot_id]] <- representative
  validations[[index]] <- data.frame(plot_id = p$plot_id, phase = phase, draws = draws, mask = mask_kind,
    unique_topologies = length(unique(topology_keys)), fraction_identical_to_original = mean(topology_differences == 0),
    mean_edge_disagreements = mean(topology_differences), max_column_weight_error = max_column_error,
    max_weight_multiset_error = max_weight_error, max_basal_weight_error = max_basal_error,
    max_self_weight_error = max_self_error, biomass_unchanged = TRUE,
    variable_SCC = sd(sim$largest_SCC) > 1e-10,
    variable_modularity = sd(sim$undirected_modularity) > 1e-10,
    variable_NODF = sd(sim$NODF) > 1e-10)
  cat(p$plot_id, "unique topologies", length(unique(topology_keys)), "of", draws, "\n")
}
null <- do.call(rbind, null_rows)
validation <- do.call(rbind, validations)
write_table(null, "results", paste0("null_", phase, "_draws.csv"))
write_table(validation, "results/diagnostics", paste0("null_", phase, "_checks.csv"))
summary_rows <- list()
for (id in plot_ids) for (metric in c("largest_SCC", "SCC_proportion", "undirected_modularity", "NODF")) {
  x <- null[null$plot_id == id, metric]
  obs <- observed[observed$plot_id == id, metric]
  s <- sd(x)
  variable <- is.finite(s) && s > 1e-10
  summary_rows[[length(summary_rows) + 1L]] <- data.frame(plot_id = id, metric = metric, observed = obs,
    null_mean = mean(x), null_sd = s, null_low95 = unname(quantile(x, .025)),
    null_high95 = unname(quantile(x, .975)), SES = if (variable) (obs - mean(x)) / s else NA_real_,
    p_lower = (1 + sum(x <= obs)) / (draws + 1), p_upper = (1 + sum(x >= obs)) / (draws + 1),
    variable = variable, draws = draws, phase = phase)
}
summary_table <- do.call(rbind, summary_rows)
write_table(summary_table, "results", paste0("null_", phase, "_summary.csv"))
saveRDS(list(mask = mask_kind, seed = seed, draws = draws, phase = phase,
  observed_matrices = lapply(plots, `[[`, "w"), representative_null_matrices = null_matrices,
  allowed_masks = lapply(plots, `[[`, "allowed")), file.path(root, "results", paste0("null_", phase, "_networks.rds")))
timing <- data.frame(phase = phase, draws_per_plot = draws, plots = length(plots),
  total_networks = draws * length(plots), elapsed_seconds = proc.time()[["elapsed"]] - started,
  R_version = as.character(getRversion()), igraph_version = as.character(packageVersion("igraph")),
  vegan_version = as.character(packageVersion("vegan")), seed = seed)
write_table(timing, "results/diagnostics", paste0("null_", phase, "_timing.csv"))
print(timing)
print(colSums(validation[, c("variable_SCC", "variable_modularity", "variable_NODF")]))
