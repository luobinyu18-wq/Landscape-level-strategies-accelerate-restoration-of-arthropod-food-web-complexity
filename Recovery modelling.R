library(rstan)
library(ggplot2)
library(dplyr)
library(gridExtra)

# 
data <- read.csv("~/Desktop/byst.csv")

attributes <- c(
  "Pollination", "Pest control", "Canopy energy flux", "Canopy web complexity",
  "Soil energy flux", "Soil web complexity", "Fungi channel", "Bacteria channel",
  "Decomposition", "SCC Size", "ES", "AS", "Cd", "Modularity", "Nestedness", "AUC"
)

# 
groups <- c(
  "Function channel", "Function channel",
  "Total energy flux", "Web structure",
  "Total energy flux", "Web structure",
  "Function channel", "Function channel", "Function channel",
  "Web structure", "Robustness", "Robustness",
  "Web structure", "Web structure", "Web structure", "Robustness"
)

# 
stan_model_code <- "
data {
  int<lower=0> N;
  int<lower=1> J; // 组数
  int<lower=1,upper=J> group[N];
  vector[N] age;
  vector[N] recovery;
  vector[J] a; // 
  vector[J] c; // 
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

# 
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

# 
age_seq <- seq(0, 120, by = 1)
params <- extract(fit)

predictions <- lapply(1:length(attributes), function(j) {
  b_est <- mean(params$b[, j])
  recovery_pred <- c_values[j] + a_values[j] * (1 - exp(-b_est * age_seq))
  recovery_pred <- pmin(recovery_pred, 120)  # 
  
  data.frame(
    age = age_seq,
    recovery = recovery_pred,
    attribute = attributes[j],
    group = groups[j]
  )
})

# 
predictions_df <- do.call(rbind, predictions)

# 
predictions_df$group <- factor(
  predictions_df$group,
  levels = c("Total energy flux", "Function channel", "Web structure", "Robustness")
)

# 
Pa <- ggplot() +
  geom_line(
    data = predictions_df,
    aes(x = age, y = recovery, color = group, group = attribute),
    linewidth = 0.6
  ) +
  scale_color_manual(
    values = c(
      "Function channel" = "purple",
      "Total energy flux" = "#006600",
      "Web structure" = "black",
      "Robustness" = "sienna"
    )
  ) +
  labs(
    title = "Predicted recovery trajectory",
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
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0, size = 15, face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
    legend.position = "top",
    axis.title = element_text(size = 15, color = "black"),
    axis.text = element_text(size = 15, color = "black"),
    legend.text = element_text(size = 15, color = "black"),
    axis.ticks.x = element_line(color = "black", linewidth = 0.5),
    axis.ticks.y = element_line(color = "black", linewidth = 0.5),
    strip.text = element_text(size = 15, color = "black")
  ) +
  coord_cartesian(clip = "off")

Pa




###################
library(rstan)

# 
# 
library(ggplot2)
library(gridExtra)

# 
params <- extract(fit)

# 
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

# 
recovery_0 <- do.call(rbind, calculate_recovery(0, params))
recovery_50 <- do.call(rbind, calculate_recovery(50, params))

# 
change_recovery <- recovery_50
change_recovery$median <- recovery_50$median - recovery_0$median
change_recovery$lower <- recovery_50$lower - recovery_0$lower
change_recovery$upper <- recovery_50$upper - recovery_0$upper

# 
calculate_time_to_recovery <- function(target, params) {
  lapply(1:length(attributes), function(j) {
    b_samples <- params$b[, j]
    
    # 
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
    
    # 
    time_samples <- time_samples[!is.na(time_samples)]
    
    # 
    time_median <- median(time_samples, na.rm = TRUE)
    time_lower <- quantile(time_samples, probs = 0.025, na.rm = TRUE)
    time_upper <- quantile(time_samples, probs = 0.975, na.rm = TRUE)
    
    # 
    data.frame(
      attribute = attributes[j],
      median = time_median,
      lower = time_lower,
      upper = time_upper,
      group = groups[j]
    )
  })
}

# 
time_to_90 <- do.call(rbind, calculate_time_to_recovery(90, params))

# 
plot_recovery <- function(data, y_label, title, y_limits = NULL) {
  p <- ggplot(data, aes(x = reorder(attribute, -median), y = median, color = group)) +
    geom_point(size = 5) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, size = 1) +
    labs(x = "Attribute", y = y_label, title = title) +
    scale_color_manual(
      values = c(
        "Function channel" = "purple",
        "Total energy flux" = "#006600",
        "Web structure" = "black",
        "Robustness" = "sienna"
      )
    ) +
    theme_minimal() +
    theme(
      panel.border = element_rect(color = "black", fill = NA, size = 0.3),
      legend.position = "none",
      axis.title = element_text(size = 15),
      plot.title = element_text(hjust = 0, size = 15, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1,size=12),
      axis.text.y = element_text(size = 15, color = "black"),
      axis.ticks.x = element_line(color = "black", size = 0.5),  # 
      axis.ticks.y = element_line(color = "black", size = 0.5)   # 
    )
  
  if (!is.null(y_limits)) {
    p <- p + ylim(y_limits)
  }
  
  return(p)
}

# 
pA <- plot_recovery(recovery_0, "Relative recovery (%)", "After 0 y", y_limits = c(0, 100))
pB <- plot_recovery(recovery_50, "Relative recovery (%)", "After 50 y", y_limits = c(0, 100))
pC <- plot_recovery(change_recovery, "Change in recovery (50y - 0y, %)", "Change in recovery", y_limits = c(0, 100))
pD <- plot_recovery(time_to_90, "Time to 90% recovery (y)", "Time to 90% recovery")

# 
grid.arrange(pA, pB, pC, pD, ncol = 2)

# 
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

# 
summary_df <- summary_df %>%
  arrange(desc(median))

# 
p1 <- ggplot(summary_df, aes(x = reorder(Attribute, -median), y = median, color = Group)) +
  geom_point(size = 5) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0, size = 1) +
  scale_color_manual(
    values = c(
      "Function channel" = "purple",
      "Total energy flux" = "#006600",
      "Web structure" = "black",
      "Robustness" = "sienna"
    )
  ) +
  theme_minimal() +
  labs(title = bquote("Predicted recovery rates (" * lambda * ")"),
       x = "Attribute",
       y = bquote("Intrinsic recovery rate (" * lambda * ")")) +
  ylim(0, 0.3) +
  theme(
    panel.border = element_rect(color = "black", fill = NA, size = 0.3),
    legend.position = "none",
    axis.title = element_text(size = 15),
    plot.title = element_text(hjust = 0, size = 15, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size=12),
    axis.text.y = element_text(size = 15, color = "black"),
    axis.ticks.x = element_line(color = "black", size = 0.5),  # 
    axis.ticks.y = element_line(color = "black", size = 0.5)   # 
  )

# 
print(p1)








