
args <- commandArgs(trailingOnly = TRUE)
if ("--help" %in% args) {
  cat("Usage: Rscript run_energy_flux.R [--plot=AG-1] [--output-dir=PATH]\n")
  quit(status = 0)
}
if (any(!grepl("^--(plot|output-dir)=.+$", args))) stop("Unknown argument; use --help.")
keys <- sub("=.*", "", args)
if (anyDuplicated(keys)) stop("Each option may be supplied once.")
for (p in c("vegan", "fluxweb")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("Install the R package: ", p)
}
script <- sub("^--file=", "", commandArgs()[grepl("^--file=", commandArgs())])
script <- gsub("~+~", " ", script, fixed = TRUE)
if (length(script) != 1L) stop("Run this entry point using Rscript.")
root <- dirname(normalizePath(script, mustWork = TRUE))
source(file.path(root, "code/energy_flux_functions.R"))
output_arg <- args[grepl("^--output-dir=", args)]
output <- if (length(output_arg)) sub("^--output-dir=", "", output_arg) else file.path(root, "generated")
dir.create(output, recursive = TRUE, showWarnings = FALSE)
nodes <- read.csv(file.path(root, "inputs/plot_guild_inputs.csv"), check.names = FALSE,
                  stringsAsFactors = FALSE, colClasses = c(plot = "character", Group = "character"))
validate_inputs(nodes)
plots <- unique(nodes$plot)
plot_arg <- args[grepl("^--plot=", args)]
if (length(plot_arg)) {
  plots <- sub("^--plot=", "", plot_arg)
  if (!plots %in% nodes$plot) stop("Unknown plot: ", plots)
}
networks <- list(); summaries <- list(); node_tables <- list(); links <- list()
for (plot in plots) {
  result <- calculate_energy_flux(nodes[nodes$plot == plot, , drop = FALSE])
  networks[[plot]] <- result
  summaries[[plot]] <- summarize_flux(result, plot)
  node_tables[[plot]] <- result$nodes[result$nodes$role != "control", , drop = FALSE]
  flow <- result$calculated_flow
  ij <- which(flow != 0, arr.ind = TRUE)
  links[[plot]] <- data.frame(plot = plot, Prey = rownames(flow)[ij[, 1]],
      Predator = colnames(flow)[ij[, 2]], calculated_flux = flow[ij],
      energy_flux_index = if (result$energy_balance_ok) flow[ij] else NA_real_,
      energy_balance_ok = result$energy_balance_ok)
  if (!result$energy_balance_ok) warning(plot, ": energy balance failed; energy_flux_index is NA.", call. = FALSE)
}
write.csv(do.call(rbind, summaries), file.path(output, "plot_energy_flux.csv"), row.names = FALSE, na = "NA")
write.csv(do.call(rbind, links), file.path(output, "energy_flux_links.csv"), row.names = FALSE, na = "NA")
write.csv(do.call(rbind, node_tables), file.path(output, "node_energy_budget.csv"), row.names = FALSE, na = "NA")
saveRDS(networks, file.path(output, "food_web_networks.rds"))
writeLines(capture.output(sessionInfo()), file.path(output, "sessionInfo.txt"))
valid <- sum(vapply(networks, function(x) x$energy_balance_ok, logical(1)))
cat("Calculated", length(networks), "food webs;", valid, "passed energy balance.\n")
cat("Outputs:", normalizePath(output), "\n")
