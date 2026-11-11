
validate_inputs <- function(nodes) {
  fields <- c("plot", "source_row", "Group", "BroadCategory", "MetabolicType",
              "role", "Example", "Biomass", "Metabolism_perBiomass", "PropN", "MassMean", "MassSD",
              "P", "L", "S", "B", "F", "Fa", "PPMRopt", "PPMRwidth",
              "Carnivore", "Agility", "PhysicalProtection", "Metabolites",
              "above", "epi", "hemi", "eu")
  missing <- setdiff(fields, names(nodes))
  if (length(missing)) stop("Missing input columns: ", paste(missing, collapse = ", "))
  if (anyDuplicated(nodes[c("plot", "Group")])) stop("Duplicate plot/group identifiers.")
  if (any(!is.finite(nodes$Biomass) | nodes$Biomass < 0)) stop("Invalid biomass values.")
  if (any(!is.finite(nodes$Metabolism_perBiomass) | nodes$Metabolism_perBiomass < 0)) {
    stop("Metabolism_perBiomass must contain finite, nonnegative rates.")
  }
  if (any(!is.finite(nodes$PropN) | nodes$PropN < 0 | nodes$PropN > 1)) {
    stop("PropN must be a nitrogen mass fraction between zero and one.")
  }
  consumers <- nodes$role == "consumer"
  if (any(!is.finite(nodes$MassMean[consumers])) ||
      any(!is.finite(nodes$MassSD[consumers]) | nodes$MassSD[consumers] <= 0)) {
    stop("Consumer body-mass distributions require finite means and positive SDs.")
  }
}

feeding_preferences <- function(nodes) {
  n <- nrow(nodes)
  resources <- which(nodes$role == "resource")
  animals <- which(nodes$role != "resource")
  if (!identical(resources, seq_len(5L))) stop("The five basal resources must precede animal rows.")
  traits <- c("P", "L", "S", "B", "F", "Fa")
  diet <- t(as.matrix(nodes[, traits]))
  omnivores <- which(apply(nodes[, traits[1:5], drop = FALSE], 1,
                           function(x) any(x == 1, na.rm = TRUE)) & nodes$Fa == 1)
  diet[diet == 0.5] <- 0.2
  allocation <- scale(diet, center = FALSE, scale = colSums(diet, na.rm = TRUE))
  if (length(omnivores)) {
    allocation[6, omnivores] <- 0.5
    allocation[1:5, omnivores] <- 0.5 * scale(diet[1:5, omnivores, drop = FALSE],
        center = FALSE, scale = colSums(diet[1:5, omnivores, drop = FALSE], na.rm = TRUE))
  }

  
  overlap <- matrix(NA_real_, n, n)
  prey_mean <- nodes$MassMean - nodes$PPMRopt * log10(100)
  prey_sd <- nodes$MassSD * nodes$PPMRwidth
  for (i in seq_len(n)) for (j in seq_len(n)) {
    if (!is.na(nodes$MassMean[i]) && !is.na(nodes$MassMean[j])) {
      value <- integrate(function(x) pmin(dnorm(x, nodes$MassMean[i], nodes$MassSD[i]),
                                          dnorm(x, prey_mean[j], prey_sd[j])),
                         lower = -Inf, upper = Inf)$value
      overlap[i, j] <- round(value, 3)
    }
  }
  overlap[is.na(overlap)] <- 1
  protection <- nodes$Carnivore * nodes$Agility * nodes$PhysicalProtection * nodes$Metabolites
  spatial <- matrix(NA_real_, n, n)
  spatial[animals, animals] <- 1 - as.matrix(vegan::vegdist(
      nodes[animals, c("above", "epi", "hemi", "eu")], method = "bray", na.rm = TRUE))
  preference <- overlap * spatial * protection
  preference[animals, ] <- scale(preference[animals, , drop = FALSE], center = FALSE,
      scale = colSums(preference[animals, , drop = FALSE], na.rm = TRUE))
  preference[animals, ] <- sweep(preference[animals, , drop = FALSE], 2, allocation[6, ], "*")
  preference[resources, ] <- allocation[1:5, ]
  preference <- round(preference, 5)
  preference[is.na(preference)] <- 0
  dimnames(preference) <- list(nodes$Group, nodes$Group)
  preference
}

calculate_energy_flux <- function(nodes) {
  nodes <- nodes[nodes$Example == 1, , drop = FALSE]
  nodes <- nodes[order(nodes$source_row), , drop = FALSE]
  if (any(nodes$Biomass[nodes$role == "control"] != 0)) stop("Control rows must have zero biomass.")
  preference <- feeding_preferences(nodes)
  rates <- nodes$Metabolism_perBiomass
  efficiencies <- round(plogis(0.471 * nodes$PropN * 100 - 2.097), 2)
  flow <- fluxweb::fluxing(mat = preference, biomasses = nodes$Biomass, losses = rates,
                           efficiencies = efficiencies, bioms.prefs = FALSE,
                           bioms.losses = TRUE, ef.level = "prey")
  
  control_columns <- which(nodes$role == "control" & nodes$Group %in% c("A", "B"))
  flow[, control_columns] <- 0
  demand <- rates * nodes$Biomass
  recovered <- colSums(flow * efficiencies) - rowSums(flow)
  ci <- which(nodes$role == "consumer")
  missing_intake <- nodes$Group[ci[demand[ci] > 0 & colSums(preference)[ci] == 0]]
  balance_error <- max(abs(recovered[ci] - demand[ci])) / max(sum(demand[ci]), .Machine$double.eps)
  valid <- all(is.finite(flow)) && min(flow) >= -1e-10 &&
           !length(missing_intake) && is.finite(balance_error) && balance_error < 1e-7
  nodes$metabolism_Wg <- rates
  nodes$assimilation_efficiency <- efficiencies
  nodes$metabolic_demand_index <- demand
  nodes$recovered_demand_index <- recovered
  nodes$balance_residual_index <- recovered - demand
  list(nodes = nodes, preferences = preference, calculated_flow = flow,
       energy_balance_ok = valid, relative_balance_error = balance_error,
       missing_intake_groups = paste(missing_intake, collapse = ";"))
}

summarize_flux <- function(result, plot) {
  z <- result$nodes
  flow <- result$calculated_flow
  consumer <- z$role == "consumer"
  f <- c(total = sum(flow),
         canopy = sum(flow[, z$BroadCategory == "Canopy arthropods", drop = FALSE]),
         ground_active = sum(flow[, z$BroadCategory == "Ground-active arthropods", drop = FALSE]),
         living_plant = sum(flow[z$Group == "Resources: Living plant material", , drop = FALSE]),
         litter = sum(flow[z$Group == "Resources: Leaf and root litter", , drop = FALSE]),
         soil_organic_matter = sum(flow[z$Group == "Resources: Soil organic matter", , drop = FALSE]),
         bacterial = sum(flow[z$Group == "Resources: Bacteria", , drop = FALSE]),
         fungal = sum(flow[z$Group == "Resources: Fungi", , drop = FALSE]),
         animal_predation = sum(flow[consumer, , drop = FALSE]))
  data.frame(plot = plot, pathway = names(f), calculated_flux = unname(f),
             energy_flux_index = if (result$energy_balance_ok) unname(f) else NA_real_,
             energy_balance_ok = result$energy_balance_ok,
             relative_balance_error = result$relative_balance_error,
             missing_intake_groups = result$missing_intake_groups, row.names = NULL)
}
