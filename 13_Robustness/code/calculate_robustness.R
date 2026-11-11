



calculate_robustness <- function(adjacency_matrix, abundance, rewiring_prob,
                                 extinction_threshold, random = TRUE) {
  abundance <- as.numeric(abundance)

  if (random) {
    resource_order <- sample(rownames(adjacency_matrix))
  } else {
    resource_order <- rownames(adjacency_matrix)[order(abundance, decreasing = FALSE)]
  }

  network <- adjacency_matrix
  initial_interactions <- colSums(adjacency_matrix)
  secondary_extinctions <- c()

  for (resource in resource_order) {
    network[resource, ] <- 0

    for (predator in colnames(network)) {
      if (sum(network[, predator]) > 0 && sum(network[, predator]) <= initial_interactions[predator] * extinction_threshold) {
        previous_resources <- which(adjacency_matrix[, predator] > 0)
        if (length(previous_resources) > 0) {
          potential_biomass <- abundance[previous_resources]
          prob_weights <- potential_biomass / sum(potential_biomass, na.rm = TRUE)
          if (!any(is.na(prob_weights)) && sum(prob_weights) > 0 && runif(1) < rewiring_prob) {
            selected <- sample(previous_resources, 1, prob = prob_weights)
            network[selected, predator] <- network[selected, predator] + 1
          }
        }
      }
    }

    remaining_predators <- sum(colSums(network) > (initial_interactions * extinction_threshold))
    remaining_resources <- sum(rowSums(network) > 0)
    remaining_species <- remaining_resources + remaining_predators
    secondary_extinctions <- c(secondary_extinctions, remaining_species)
  }

  robustness <- sum(secondary_extinctions) / (length(secondary_extinctions) * (nrow(adjacency_matrix) + ncol(adjacency_matrix)))
  return(robustness)
}
