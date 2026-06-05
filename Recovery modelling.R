library(rstan)
library(ggplot2)
library(dplyr)
library(gridExtra)

# ==============================================================================
# Global settings
# ==============================================================================

text_size <- 15

attributes <- c(
  "Pollination",
  "Herbivory control",
  "Canopy energy flux",
  "Canopy food web interaction",
  "Soil energy flux",
  "Soil food web interaction",
  "Fungi channel",
  "Bacteria channel",
  "Decomposition",
  "SCC size",
  "ES",
  "AS",
  "Directed connectance",
  "Modularity",
  "Nestedness",
  "AUC"
)

groups <- c(
  "Function channel", "Function channel",
  "Total energy flux", "Web structure",
  "Total energy flux", "Web structure",
  "Function channel", "Function channel", "Function channel",
  "Web structure", "Robustness", "Robustness",
  "Web structure", "Web structure", "Web structure", "Robustness"
)

group_levels <- c(
  "Total energy flux",
  "Function channel",
  "Web structure",
  "Robustness"
)

group_colors <- c(
  "Function channel" = "purple",
  "Total energy flux" = "#006600",
  "Web structure" = "black",
  "Robustness" = "sienna"
)

# ==============================================================================
# Unified theme: all text black, same size, not bold
# ==============================================================================

theme_black_plain <- function(show_legend = FALSE) {
  theme_minimal() +
    theme(
      plot.title = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
      
      axis.title = element_text(size = text_size, color = "black", face = "plain"),
      axis.text.x = element_text(
        size = text_size,
        color = "black",
        face = "plain",
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
      axis.text.y = element_text(size = text_size, color = "black", face = "plain"),
      
      axis.ticks.x = element_line(color = "black", linewidth = 0.5),
      axis.ticks.y = element_line(color = "black", linewidth = 0.5),
      
      legend.position = ifelse(show_legend, "top", "none"),
      legend.title = element_text(size = text_size, color = "black", face = "plain"),
      legend.text = element_text(size = text_size, color = "black", face = "plain"),
      
      strip.text = element_text(size = text_size, color = "black", face = "plain"),
      
      plot.margin = margin(t = 5, r = 8, b = 15, l = 8, unit = "pt")
    )
}

# ==============================================================================
# Stan model
# ==============================================================================

stan_model_code <- "
data {
  int<lower=0> N;
  int<lower=1> J;
  int<lower=1,upper=J> group[N];
  vector[N] age;
  vector[N] recovery;
  vector[J] a;
  vector[J] c;
}
parameters {
  real<lower=0> b[J];
  real<lower=0> mu_b;
  real<lower=0> sigma_b;
}
model {
  b ~ normal(mu_b, sigma_b);

  for (n in 1:N) {
    recovery[n] ~ normal(c[group[n]] + a[group[n]] * (1 - exp(-b[group[n]] * age[n])), 5);
  }

  mu_b ~ normal(0.05, 0.02);
  sigma_b ~ cauchy(0, 0.01);
}
"

# ==============================================================================
# Function: fit model and generate all plots for one dataset
# ==============================================================================

run_recovery_analysis <- function(file_path) {
  
  data <- read.csv(file_path)
  
  attr_indices <- as.numeric(factor(data$attribute))
  a_values <- tapply(data$a, attr_indices, unique)
  c_values <- tapply(data$c, attr_indices, unique)
  
  stan_data <- list(
    N = nrow(data),
    J = length(attributes),
    group = attr_indices,
    age = data$age,
    recovery = data$recovery,
    a = a_values,
    c = c_values
  )
  
  fit <- stan(
    model_code = stan_model_code,
    data = stan_data,
    iter = 10000,
    chains = 8,
    cores = 8
  )
  
  params <- extract(fit)
  
  # --------------------------------------------------------------------------
  # Predicted recovery trajectories
  # --------------------------------------------------------------------------
  
  age_seq <- seq(0, 120, by = 1)
  
  predictions <- lapply(1:length(attributes), function(j) {
    b_est <- mean(params$b[, j])
    recovery_pred <- c_values[j] + a_values[j] * (1 - exp(-b_est * age_seq))
    recovery_pred <- pmin(recovery_pred, 120)
    
    data.frame(
      age = age_seq,
      recovery = recovery_pred,
      attribute = attributes[j],
      group = groups[j]
    )
  })
  
  predictions_df <- do.call(rbind, predictions)
  predictions_df$group <- factor(predictions_df$group, levels = group_levels)
  
  p_traj <- ggplot() +
    geom_line(
      data = predictions_df,
      aes(x = age, y = recovery, color = group, group = attribute),
      linewidth = 0.6
    ) +
    scale_color_manual(values = group_colors) +
    labs(
      x = "Time (y)",
      y = "Relative recovery (%)",
      color = ""
    ) +
    scale_x_continuous(
      breaks = seq(0, 120, by = 20),
      limits = c(0, 120)
    ) +
    scale_y_continuous(
      breaks = seq(0, 100, by = 20),
      limits = c(0, 100)
    ) +
    geom_hline(yintercept = 90, linetype = "dashed", color = "gray") +
    geom_vline(xintercept = 20, linetype = "dashed", color = "gray") +
    geom_vline(xintercept = 50, linetype = "dashed", color = "gray") +
    facet_wrap(~ group, ncol = 2) +
    theme_black_plain(show_legend = TRUE) +
    theme(
      axis.text.x = element_text(size = text_size, color = "black", face = "plain", angle = 0, hjust = 0.5)
    ) +
    coord_cartesian(clip = "off")
  
  # --------------------------------------------------------------------------
  # Recovery values at specific times
  # --------------------------------------------------------------------------
  
  calculate_recovery <- function(age, params) {
    lapply(1:length(attributes), function(j) {
      b_samples <- params$b[, j]
      recovery_samples <- sapply(1:length(b_samples), function(i) {
        c_values[j] + a_values[j] * (1 - exp(-b_samples[i] * age))
      })
      
      data.frame(
        attribute = attributes[j],
        median = median(recovery_samples),
        lower = quantile(recovery_samples, 0.025),
        upper = quantile(recovery_samples, 0.975),
        group = groups[j]
      )
    })
  }
  
  recovery_0 <- do.call(rbind, calculate_recovery(0, params))
  recovery_50 <- do.call(rbind, calculate_recovery(50, params))
  
  change_recovery <- recovery_50
  change_recovery$median <- recovery_50$median - recovery_0$median
  change_recovery$lower <- recovery_50$lower - recovery_0$lower
  change_recovery$upper <- recovery_50$upper - recovery_0$upper
  
  # --------------------------------------------------------------------------
  # Time to 90% recovery
  # --------------------------------------------------------------------------
  
  calculate_time_to_recovery <- function(target, params) {
    lapply(1:length(attributes), function(j) {
      b_samples <- params$b[, j]
      
      time_samples <- sapply(1:length(b_samples), function(i) {
        b <- b_samples[i]
        a <- a_values[j]
        c <- c_values[j]
        
        if (b > 0 && a > target - c) {
          (1 / b) * log(a / (a - target + c))
        } else {
          NA
        }
      })
      
      time_samples <- time_samples[!is.na(time_samples)]
      
      data.frame(
        attribute = attributes[j],
        median = median(time_samples, na.rm = TRUE),
        lower = quantile(time_samples, probs = 0.025, na.rm = TRUE),
        upper = quantile(time_samples, probs = 0.975, na.rm = TRUE),
        group = groups[j]
      )
    })
  }
  
  time_to_90 <- do.call(rbind, calculate_time_to_recovery(90, params))
  
  # --------------------------------------------------------------------------
  # Generic point + errorbar plot
  # --------------------------------------------------------------------------
  
  plot_recovery <- function(data, y_label, y_limits = NULL) {
    p <- ggplot(data, aes(x = reorder(attribute, -median), y = median, color = group)) +
      geom_point(size = 5) +
      geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, linewidth = 1) +
      labs(
        x = NULL,
        y = y_label
      )+
      scale_color_manual(values = group_colors) +
      theme_black_plain(show_legend = FALSE)
    
    if (!is.null(y_limits)) {
      p <- p + ylim(y_limits)
    }
    
    return(p)
  }
  
  p_0 <- plot_recovery(
    recovery_0,
    y_label = "Relative recovery (%)",
    y_limits = c(0, 100)
  )
  
  p_50 <- plot_recovery(
    recovery_50,
    y_label = "Relative recovery (%)",
    y_limits = c(0, 100)
  )
  
  p_change <- plot_recovery(
    change_recovery,
    y_label = "Change in recovery (50y - 0y, %)",
    y_limits = c(0, 100)
  )
  
  p_time90 <- plot_recovery(
    time_to_90,
    y_label = "Time to 90% recovery (y)"
  )
  
  # --------------------------------------------------------------------------
  # Intrinsic recovery rate
  # --------------------------------------------------------------------------
  
  recovery_rates <- params$b
  
  summary_stats <- apply(recovery_rates, 2, function(x) {
    median_val <- median(x)
    ci_lower <- quantile(x, 0.025)
    ci_upper <- quantile(x, 0.975)
    c(median = median_val, lower = ci_lower, upper = ci_upper)
  })
  
  summary_df <- as.data.frame(t(summary_stats))
  colnames(summary_df) <- c("median", "lower", "upper")
  summary_df$Attribute <- factor(attributes, levels = attributes)
  summary_df$Group <- factor(groups, levels = unique(groups))
  
  summary_df <- summary_df %>%
    arrange(desc(median))
  
  p_rate <- ggplot(summary_df, aes(x = reorder(Attribute, -median), y = median, color = Group)) +
    geom_point(size = 5) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, linewidth = 1) +
    scale_color_manual(values = group_colors) +
    labs(
      x = NULL,
      y = bquote("Intrinsic recovery rate (" * lambda * ")")
    ) +
    ylim(0, 0.3) +
    theme_black_plain(show_legend = FALSE)
  
  return(list(
    fit = fit,
    trajectory = p_traj,
    recovery_0 = p_0,
    recovery_50 = p_50,
    change_recovery = p_change,
    time_to_90 = p_time90,
    recovery_rate = p_rate,
    recovery_0_data = recovery_0,
    recovery_50_data = recovery_50,
    change_recovery_data = change_recovery,
    time_to_90_data = time_to_90,
    recovery_rate_data = summary_df
  ))
}

# ==============================================================================
# Run analysis for high and low semi-natural habitat cover datasets
# ==============================================================================

result_high <- run_recovery_analysis("~/Desktop/byst.csv")
result_low  <- run_recovery_analysis("~/Desktop/bystl.csv")

# ==============================================================================
# Extract plots
# ==============================================================================

Pa <- result_high$trajectory
Pb <- result_low$trajectory

pA <- result_high$recovery_0
pB <- result_high$recovery_50
pC <- result_high$change_recovery
pD <- result_high$time_to_90
p1 <- result_high$recovery_rate

pE <- result_low$recovery_0
pF <- result_low$recovery_50
pG <- result_low$change_recovery
pH <- result_low$time_to_90
p2 <- result_low$recovery_rate

# ==============================================================================
# Display final combined figure
# ==============================================================================
final_plot <- arrangeGrob(
  Pa, Pb,
  pA, pE,
  pB, pF,
  pC, pG,
  pD, pH,
  p1, p2,
  ncol = 2,
  padding = unit(0.3, "line")
)

grid::grid.newpage()
grid::grid.draw(final_plot)
ggsave(
  filename = "~/Desktop/recovery_combined_figure.pdf",
  plot = final_plot,
  width = 13,
  height = 30,
  units = "in",
  limitsize = FALSE
)
