# 
library(igraph)

# 
setwd("~/Desktop/Robustness")

# 


# 
resources <- rownames(adjacency_matrix)
aligned_abundance <- abundance_data[resources, "Biomass", drop = FALSE]

# 
calculate_robustness <- function(adjacency_matrix, abundance, rewiring_prob = 0.2, extinction_threshold = 0.25, random = TRUE) {
  abundance <- as.numeric(abundance)
  
  # 
  if (random) {
    resource_order <- sample(rownames(adjacency_matrix))  # 
  } else {
    resource_order <- rownames(adjacency_matrix)[order(abundance, decreasing = FALSE)]  # 
  }
  
  network <- adjacency_matrix
  initial_interactions <- colSums(adjacency_matrix)  # 
  secondary_extinctions <- c()
  
  for (resource in resource_order) {
    # 
    network[resource, ] <- 0
    
    # 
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
    
    #
    remaining_predators <- sum(colSums(network) > (initial_interactions * extinction_threshold))
    remaining_resources <- sum(rowSums(network) > 0)
    remaining_species <- remaining_resources + remaining_predators
    secondary_extinctions <- c(secondary_extinctions, remaining_species)
  }
  
  # 
  robustness <- sum(secondary_extinctions) / (length(secondary_extinctions) * (nrow(adjacency_matrix) + ncol(adjacency_matrix)))
  
  #
  return(robustness)
}

# 
aligned_abundance <- as.numeric(as.matrix(aligned_abundance))

# 
extinction_thresholds <- seq(0.1, 0.75, by = 0.05)  # 
num_simulations <- 1000  # 

# 
random_results <- data.frame(Threshold = extinction_thresholds, Mean_Robustness = NA, SD_Robustness = NA)
sorted_results <- data.frame(Threshold = extinction_thresholds, Mean_Robustness = NA, SD_Robustness = NA)

# 
for (threshold in extinction_thresholds) {
  # 
  random_scores <- replicate(num_simulations, {
    calculate_robustness(adjacency_matrix, aligned_abundance, rewiring_prob = 0.5, extinction_threshold = threshold, random = TRUE)
  })
  #
  sorted_scores <- replicate(num_simulations, {
    calculate_robustness(adjacency_matrix, aligned_abundance, rewiring_prob = 0.5, extinction_threshold = threshold, random = FALSE)
  })
  
  #
  random_results[random_results$Threshold == threshold, ] <- c(threshold, mean(random_scores), sd(random_scores))
  sorted_results[sorted_results$Threshold == threshold, ] <- c(threshold, mean(sorted_scores), sd(sorted_scores))
}

# 
print(random_results)
print(sorted_results)

# 
plot(random_results$Threshold, random_results$Mean_Robustness, type = "b", col = "blue", 
     ylim = range(c(random_results$Mean_Robustness, sorted_results$Mean_Robustness)), 
     xlab = "Extinction threshold", ylab = "Average robustness", main = "")
lines(sorted_results$Threshold, sorted_results$Mean_Robustness, type = "b", col = "red")
legend("topleft", legend = c("random loss", "rank loss"), col = c("blue", "red"), lty = 1, pch = 1)
# 
hist(random_robustness_scores, 
     col = rgb(0, 0, 1, 0.5), 
     xlim = c(min(c(random_robustness_scores, sorted_robustness_scores)), 
              max(c(random_robustness_scores, sorted_robustness_scores))), 
     main = "random loss vs rank loss", 
     xlab = "robustness score", 
     breaks = 20, 
     prob = TRUE)
hist(sorted_robustness_scores, 
     col = rgb(1, 0, 0, 0.5), 
     add = TRUE, 
     breaks = 20, 
     prob = TRUE)

# 
lines(density(random_robustness_scores), col = "blue", lwd = 2)
lines(density(sorted_robustness_scores), col = "red", lwd = 2)

# 
legend("topright", 
       legend = c("random loss", "rank loss"), 
       fill = c(rgb(0, 0, 1, 0.5), rgb(1, 0, 0, 0.5)))


################################################
################################################
################################################
################################################
################################################
################################################
################################################
# 
library(igraph)

# 
setwd("~/Desktop/Robustness")

# 
adjacency_matrix <- as.matrix(read.csv("AG-1-matrix_Adjacency.csv", row.names = 1))
abundance_data <- read.csv("AG-1-Abundance.csv", row.names = 1)

# 
resources <- rownames(adjacency_matrix)
aligned_abundance <- abundance_data[resources, "Biomass", drop = FALSE]

# 
calculate_robustness <- function(adjacency_matrix, abundance, rewiring_prob = 0.2, extinction_threshold = 0.5, random = TRUE) {
  abundance <- as.numeric(abundance)
  
  # 
  if (random) {
    resource_order <- sample(rownames(adjacency_matrix))  # 
  } else {
    resource_order <- rownames(adjacency_matrix)[order(abundance, decreasing = FALSE)]  # 
  }
  
  network <- adjacency_matrix
  initial_interactions <- colSums(adjacency_matrix)  # 
  secondary_extinctions <- c()
  
  for (resource in resource_order) {
    # 
    network[resource, ] <- 0
    
    # 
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
    
    # 
    remaining_predators <- sum(colSums(network) > (initial_interactions * extinction_threshold))
    remaining_resources <- sum(rowSums(network) > 0)
    remaining_species <- remaining_resources + remaining_predators
    secondary_extinctions <- c(secondary_extinctions, remaining_species)
  }
  
  # 
  robustness <- sum(secondary_extinctions) / (length(secondary_extinctions) * (nrow(adjacency_matrix) + ncol(adjacency_matrix)))
  
  # 
  return(robustness)
}

# 
aligned_abundance <- as.numeric(as.matrix(aligned_abundance))

# 
rewiring_probs <- c(0.0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0)  # 
num_simulations <- 1000  # 
extinction_threshold <- 0.5  # 

# 
results <- list()
for (prob in rewiring_probs) {
  results[[as.character(prob)]] <- list(
    random = data.frame(Robustness = numeric(num_simulations)),
    sorted = data.frame(Robustness = numeric(num_simulations))
  )
}

# 
for (prob in rewiring_probs) {
  # 
  random_scores <- replicate(num_simulations, {
    calculate_robustness(adjacency_matrix, aligned_abundance, rewiring_prob = prob, extinction_threshold = extinction_threshold, random = TRUE)
  })
  
  # 
  sorted_scores <- replicate(num_simulations, {
    calculate_robustness(adjacency_matrix, aligned_abundance, rewiring_prob = prob, extinction_threshold = extinction_threshold, random = FALSE)
  })
  
  # 
  results[[as.character(prob)]]$random$Robustness <- random_scores
  results[[as.character(prob)]]$sorted$Robustness <- sorted_scores
}

# 
summary_results <- data.frame(
  Rewiring_Prob = rewiring_probs,
  Random_Mean = sapply(rewiring_probs, function(p) mean(results[[as.character(p)]]$random$Robustness)),
  Random_SD = sapply(rewiring_probs, function(p) sd(results[[as.character(p)]]$random$Robustness)),
  Sorted_Mean = sapply(rewiring_probs, function(p) mean(results[[as.character(p)]]$sorted$Robustness)),
  Sorted_SD = sapply(rewiring_probs, function(p) sd(results[[as.character(p)]]$sorted$Robustness))
)

# 
print(summary_results)

# 
plot(summary_results$Rewiring_Prob, summary_results$Random_Mean, type = "b", col = "blue",
     ylim = range(c(summary_results$Random_Mean, summary_results$Sorted_Mean)),
     xlab = "Rewiring Probability", ylab = "Average Robustness",
     main = "Effect of Rewiring Probability on Robustness")
arrows(summary_results$Rewiring_Prob, summary_results$Random_Mean - summary_results$Random_SD,
       summary_results$Rewiring_Prob, summary_results$Random_Mean + summary_results$Random_SD,
       angle = 90, code = 3, length = 0.1, col = "blue")
lines(summary_results$Rewiring_Prob, summary_results$Sorted_Mean, type = "b", col = "red")
arrows(summary_results$Rewiring_Prob, summary_results$Sorted_Mean - summary_results$Sorted_SD,
       summary_results$Rewiring_Prob, summary_results$Sorted_Mean + summary_results$Sorted_SD,
       angle = 90, code = 3, length = 0.1, col = "red")
legend("topleft", legend = c("Random Loss", "Sorted Loss"), col = c("blue", "red"), lty = 1, pch = 1)
######################################
######################################
######################################
######################################
######################################
######################################
######################################
#######
library(igraph)

# 
setwd("~/Desktop/Robustness")

# 
adjacency_matrix <- as.matrix(read.csv("AG-1-matrix_Adjacency.csv", row.names = 1))
abundance_data <- read.csv("AG-1-Abundance.csv", row.names = 1)

# 
resources <- rownames(adjacency_matrix)
aligned_abundance <- abundance_data[resources, "Biomass", drop = FALSE]

# 
calculate_robustness <- function(adjacency_matrix, abundance, rewiring_prob = 0.2, extinction_threshold = 0.25, random = TRUE) {
  abundance <- as.numeric(abundance)
  
  # 
  if (random) {
    resource_order <- sample(rownames(adjacency_matrix))  # 
  } else {
    resource_order <- rownames(adjacency_matrix)[order(abundance, decreasing = FALSE)]  # 
  }
  
  network <- adjacency_matrix
  initial_interactions <- colSums(adjacency_matrix)  # 
  secondary_extinctions <- c()
  
  for (resource in resource_order) {
    # 
    network[resource, ] <- 0
    
    # 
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
    
    # 
    remaining_predators <- sum(colSums(network) > (initial_interactions * extinction_threshold))
    remaining_resources <- sum(rowSums(network) > 0)
    remaining_species <- remaining_resources + remaining_predators
    secondary_extinctions <- c(secondary_extinctions, remaining_species)
  }
  
  # 
  robustness <- sum(secondary_extinctions * colSums(network)) / (length(secondary_extinctions) * sum(initial_interactions))
  return(robustness)
}

# 
aligned_abundance <- as.numeric(as.matrix(aligned_abundance))

# 
extinction_thresholds <- seq(0.1, 0.75, by = 0.05)  # 
num_simulations <- 100  # 

# 
random_results <- data.frame(Threshold = extinction_thresholds, Mean_Robustness = NA, SD_Robustness = NA)
sorted_results <- data.frame(Threshold = extinction_thresholds, Mean_Robustness = NA, SD_Robustness = NA)

# 
for (threshold in extinction_thresholds) {
  # 
  random_scores <- replicate(num_simulations, {
    calculate_robustness(adjacency_matrix, aligned_abundance, rewiring_prob = 0.5, extinction_threshold = threshold, random = TRUE)
  })
  # 
  sorted_scores <- replicate(num_simulations, {
    calculate_robustness(adjacency_matrix, aligned_abundance, rewiring_prob = 0.5, extinction_threshold = threshold, random = FALSE)
  })
  
  # 
  random_results[random_results$Threshold == threshold, ] <- c(threshold, mean(random_scores), sd(random_scores))
  sorted_results[sorted_results$Threshold == threshold, ] <- c(threshold, mean(sorted_scores), sd(sorted_scores))
}

# 
print(random_results)
print(sorted_results)

