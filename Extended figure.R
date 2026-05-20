####################
# 加载必要的包
library(ggplot2)
library(tidyr)

# 
data <- read.csv("~/Desktop/Heterogeneity.csv")

# 
columns_to_plot <- c("Age", "All", "Nature", "Shrub", "River")
data_long <- data %>%
  pivot_longer(cols = all_of(columns_to_plot), names_to = "Variable", values_to = "Value")

# 
ggplot(data_long, aes(x = Value)) +
  geom_histogram(bins = 10, color = "black", fill = "gray", alpha = 0.6) +
  facet_wrap(~Variable, scales = "free", nrow = 1) +  # 
  theme_minimal() + ylim(0,15)+
  labs(x = "Value", y = "Counts",
       title = "") +
  theme(
    strip.background = element_rect(fill = "white", color = NA), # 
    strip.text = element_text(size = 15, face = "bold"),          # 
    axis.title = element_text(size = 15),                        # 
    axis.text = element_text(size = 15, color = "black"),         # 
    axis.ticks = element_line(color = "black", size = 0.5),       # 
    axis.ticks.length = unit(0.2, "cm"),                         # 
    plot.title = element_text(hjust = 0.5, size = 15)            # 
  )
########################################
#######################################
# 
library(ggplot2)
library(broom)
library(patchwork)

# 
normalize <- function(x) {
  return((x - min(x, na.rm = TRUE)) / (max(x, na.rm = TRUE) - min(x, na.rm = TRUE)))
}

# 
independent_vars <- c("SCC.size", "Directed.connectance", "Modularity", 
                      "Nestedness", "Canopy.complexity", "Soil.complexity")
dependent_vars <- c("AUC", "Error.sensitivity", "Attack.sensitivity")

data_normalized <- data
data_normalized[independent_vars] <- lapply(data[independent_vars], normalize)
data_normalized[dependent_vars] <- lapply(data[dependent_vars], normalize)

# 
plot_list <- list()

# 
for (indep_var in independent_vars) {
  for (dep_var in dependent_vars) {
    # 
    model <- lm(as.formula(paste(dep_var, "~", indep_var)), data = data_normalized)
    model_summary <- summary(model)
    p_value <- signif(model_summary$coefficients[2, 4], digits = 3)  # 
    r_squared <- signif(model_summary$r.squared, digits = 3)  # 
    
    # 
    line_type <- ifelse(p_value < 0.05, "solid", "dashed")
    show_se <- p_value < 0.05  # 
    
    # 
    p <- ggplot(data_normalized, aes_string(x = indep_var, y = dep_var)) +
      geom_point(color = "gray", alpha = 0.9, size = 3) +  # 
      geom_smooth(method = "lm", se = show_se, color = "red", linetype = line_type, alpha = 0.3) +  # 
      theme_minimal() +
      labs(
        x = paste("", indep_var),
        y = paste("", dep_var),
        title = paste(dep_var, "vs", indep_var, "(Normalized)")
      ) +
      annotate("text", x = 0.6, y = 0.3, 
               label = paste("p =", p_value, "\nR² =", r_squared),
               size = 4, hjust = 0, color = "black") +  #
      theme(
        plot.title = element_text(hjust = 0.5, size = 0),  # 
        axis.title = element_text(size = 15),
        axis.text = element_text(size = 15, color = "black"),  # 
        axis.ticks = element_line(color = "black", size = 0.5),  # 
        axis.ticks.length = unit(0.2, "cm")  # 
      )
    
    # 
    plot_list <- append(plot_list, list(p))
  }
}

# 
final_plot <- wrap_plots(plotlist = plot_list, ncol = 3)  # 
print(final_plot)
######################
######################
######################
data <- read.csv("~/Desktop/Heterogeneity.csv")
# 
library(ggplot2)
library(lme4)
library(broom.mixed)
library(dplyr)
library(patchwork)

# 
data_standardized <- data
data_standardized[independent_vars] <- scale(data[independent_vars])
data_standardized[dependent_vars] <- scale(data[dependent_vars])

# 
results <- list()

# 
for (indep_var in independent_vars) {
  for (dep_var in dependent_vars) {
    # 
    formula <- as.formula(paste(dep_var, "~", indep_var, "+ (1 | Plot)"))
    model <- lmer(formula, data = data_standardized)
    
    # 
    model_summary <- tidy(model, effects = "fixed")  # 
    model_summary$Dependent <- dep_var
    model_summary$Independent <- indep_var
    
    # 
    results[[paste(dep_var, indep_var, sep = "_")]] <- model_summary
  }
}

# 
final_results <- do.call(rbind, results)

# 
final_results <- final_results %>% filter(term != "(Intercept)")

# 
final_results <- final_results %>%
  arrange(Dependent, desc(estimate)) %>%
  mutate(Independent = factor(Independent, levels = unique(Independent)))

# 
plots <- list()

for (dep_var in dependent_vars) {
  plot_data <- final_results %>% filter(Dependent == dep_var)
  
  p <- ggplot(plot_data, aes(x = estimate, y = Independent)) +
    geom_point(color = "black", size = 3) +
    geom_errorbarh(aes(xmin = estimate - std.error, xmax = estimate + std.error),
                   height = 0.1, color = "black") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "red") +  # 
    xlim(-1, 1) +  #
    theme_minimal() +
    labs(
      title = paste("Forest Plot for", dep_var),
      x = "Estimate (with Std. Error)",
      y = "Independent Variables"
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 15),  # 标题
      axis.text = element_text(size = 15),  # 
      axis.title = element_text(size = 15),  # 
      axis.ticks.x = element_line(color = "black", size = 0.5),  # 
      axis.ticks.y = element_line(color = "black", size = 0.5)   # 
    )
  
  plots[[dep_var]] <- p
}

# 
final_plot <- plots[[1]] | plots[[2]] | plots[[3]]  # 
print(final_plot)


######################################################
######################################################
######################################################
######################################################
######################################################
######################################################
# 
library(ggplot2)
library(MASS)  # 

# 
data <- read.csv("~/Desktop/T-A.csv")

# 
str(data)
# 
data$Extinction_threshold <- data$Extinction_threshold + 0.0001
# 
model_log <- nls(AUC ~ a + b * log(Extinction_threshold), 
                 data = data, 
                 start = list(a = 0, b = 1))  # 

# 
summary(model_log)

# 
coef_log <- coef(model_log)
a <- coef_log["a"]
b <- coef_log["b"]

# 
p_value <- summary(model_log)$parameters["b", "Pr(>|t|)"]

# 
y_pred <- predict(model_log)
ss_total <- sum((data$AUC - mean(data$AUC))^2)
ss_residual <- sum((data$AUC - y_pred)^2)
r_squared <- 1 - (ss_residual / ss_total)

# 
new_data <- data.frame(Extinction_threshold = seq(min(data$Extinction_threshold), 
                                                  max(data$Extinction_threshold), length.out = 100))
new_data$fit <- predict(model_log, newdata = new_data)

# 
n_sim <- 1000
sim_params <- mvrnorm(n_sim, mu = coef(model_log), Sigma = vcov(model_log))  # 
sim_fits <- apply(sim_params, 1, function(p) {
  p["a"] + p["b"] * log(new_data$Extinction_threshold)
})
new_data$lwr <- apply(sim_fits, 1, quantile, probs = 0.025)  # 
new_data$upr <- apply(sim_fits, 1, quantile, probs = 0.975)  # 

# 
ggplot(data, aes(x = Extinction_threshold, y = AUC)) +
  geom_point(color = "black", size = 3, alpha = 0.7, 
             position = position_jitter(height = 0.01, width = 0)) +  # 
  geom_ribbon(data = new_data, aes(x = Extinction_threshold, ymin = lwr, ymax = upr), 
              inherit.aes = FALSE, fill = "gray", alpha = 0.3) +  # 
  geom_line(data = new_data, aes(x = Extinction_threshold, y = fit), 
            inherit.aes = FALSE, color = "red", size = 1) +  # 
  labs(
    title = "Logarithmic Fit: Extinction Threshold vs. AUC",
    x = "Extinction Threshold",
    y = "AUC"
  ) +
  annotate(
    "text", x = max(data$Extinction_threshold) * 0.7, y = max(data$AUC) * 0.9,
    label = paste0(
      "R² = ", signif(r_squared, 3), 
      "\nP = ", signif(p_value, 3), 
      "\na = ", signif(a, 3), 
      "\nb = ", signif(b, 3)
    ),
    size = 5, vjust = 3, hjust = 0, color = "black"
  ) +  # 
  scale_x_continuous(breaks = seq(floor(min(data$Extinction_threshold)), 
                                  ceiling(max(data$Extinction_threshold)), by = 0.05)) +  # 
  scale_y_continuous(breaks = seq(0.15, 0.65, by = 0.05), limits = c(0.15, 0.65)) +  # 
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title = element_text(size = 14, face = "bold"),
    axis.text.x = element_text(size = 12, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.ticks.x = element_line(color = "black", size = 0.5),  # 
    axis.ticks.y = element_line(color = "black", size = 0.5),  # 
    axis.line = element_blank()  # 
  )

######################################################
######################################################
######################################################
######################################################
######################################################
######################################################
########################################重布线概率
# 
library(ggplot2)
library(MASS)  # 

# 
data <- read.csv("~/Desktop/T-A.csv")

# 
str(data)

# 
data$Rewiring_threshold <- data$Rewiring_threshold + 0.02

# 
model_log <- nls(AUC ~ a + b * log(Rewiring_threshold), 
                 data = data, 
                 start = list(a = 0, b = 1))  # 

# 
summary(model_log)

# 
coef_log <- coef(model_log)
a <- coef_log["a"]
b <- coef_log["b"]

# 
p_value <- summary(model_log)$parameters["b", "Pr(>|t|)"]

# 
y_pred <- predict(model_log)
ss_total <- sum((data$AUC - mean(data$AUC))^2)
ss_residual <- sum((data$AUC - y_pred)^2)
r_squared <- 1 - (ss_residual / ss_total)

# 
new_data <- data.frame(Rewiring_threshold = seq(min(data$Rewiring_threshold), 
                                                max(data$Rewiring_threshold), length.out = 100))
new_data$fit <- predict(model_log, newdata = new_data)

# 
library(MASS)
n_sim <- 1000
sim_params <- mvrnorm(n_sim, mu = coef(model_log), Sigma = vcov(model_log))  # 
sim_fits <- apply(sim_params, 1, function(p) {
  p["a"] + p["b"] * log(new_data$Rewiring_threshold)
})
new_data$lwr <- apply(sim_fits, 1, quantile, probs = 0.025)  # 
new_data$upr <- apply(sim_fits, 1, quantile, probs = 0.975)  # 

# 
ggplot(data, aes(x = Rewiring_threshold-0.02, y = AUC)) +
  geom_point(color = "black", size = 3, alpha = 0.7, 
             position = position_jitter(height = 0.01, width = 0)) +  # 
  geom_ribbon(data = new_data, aes(x = Rewiring_threshold-0.02, ymin = lwr, ymax = upr), 
              inherit.aes = FALSE, fill = "gray", alpha = 0.3) +  # 
  geom_line(data = new_data, aes(x = Rewiring_threshold-0.02, y = fit), 
            inherit.aes = FALSE, color = "red", size = 1) +  # 
  labs(
    title = "Logarithmic Fit: Rewiring Probability vs. AUC",
    x = "Rewiring probability",
    y = "AUC"
  ) +
  annotate(
    "text", x = max(data$Rewiring_threshold) * 0.7, y = max(data$AUC) * 0.9,
    label = paste0(
      "R² = ", signif(r_squared, 3), 
      "\nP = ", signif(p_value, 3), 
      "\na = ", signif(a, 3), 
      "\nb = ", signif(b, 3)
    ),
    size = 6, vjust = 3, hjust = 0, color = "black"
  ) +  # 
  scale_x_continuous(breaks = seq(floor(min(data$Rewiring_threshold)), 
                                  ceiling(max(data$Rewiring_threshold)), by = 0.1)) +  # 
  scale_y_continuous(breaks = seq(0.15, 0.65, by = 0.05), limits = c(0.15, 0.65)) +  # 
  theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    axis.title = element_text(size = 16, face = "bold"),
    axis.text.x = element_text(size = 16, color = "black"),
    axis.text.y = element_text(size = 16, color = "black"),
    axis.ticks.x = element_line(color = "black", size = 0.5),  # 
    axis.ticks.y = element_line(color = "black", size = 0.5),  # 
    axis.line = element_blank()  # 
  )





######################################
######################################
######################################
###### 
data <- read.csv("~/Desktop/Order-level.csv")

# 
library(ggplot2)

# 
data$Color <- ifelse(data$Taxa %in% c("Hymenoptera", "Diptera"), "red", "lightgray")

# 
ggplot(data, aes(x = reorder(Taxa, Richness), y = Richness, fill = Color)) +
  geom_bar(stat = "identity", color = NA, width = 0.9) + # 
  coord_flip() + # 
  theme_classic() + # 
  labs(x = "Taxa", y = "Richness") + # 
  scale_fill_identity() + # 
  scale_y_continuous(expand = c(0, 0), limits = c(0, 200)) + # 
  theme(
    axis.title.y = element_text(size = 18),
    axis.title.x = element_text(size = 18),
    axis.text.y = element_text(size = 16), # 
    axis.text.x = element_text(size = 16), # 
    axis.ticks.y = element_blank(), # 
    axis.line.y = element_blank(), # 
    axis.line.x = element_line(size = 0.8), # 
    axis.ticks.x = element_line(size = 0.8), # 
    axis.ticks.length = unit(3, "mm"), # 
    plot.margin = unit(c(1, 1, 1, 1), "cm") # 
  )

# 
ggplot(data, aes(x = reorder(Taxa, Abundance), y = Abundance, fill = Color)) +
  geom_bar(stat = "identity", color = NA, width = 0.9) + # 
  coord_flip() + # 
  theme_classic() + # 
  labs(x = "Taxa", y = "Abundance") + # 
  scale_fill_identity() + # 
  scale_y_continuous(expand = c(0, 0), limits = c(0, 50000)) + # 
  theme(
    axis.title.y = element_text(size = 18),
    axis.title.x = element_text(size = 18),
    axis.text.y = element_text(size = 16), # 
    axis.text.x = element_text(size = 16), # 
    axis.ticks.y = element_blank(), # 
    axis.line.y = element_blank(), # 
    axis.line.x = element_line(size = 0.8), # 
    axis.ticks.x = element_line(size = 0.8), #
    axis.ticks.length = unit(3, "mm"), # 
    plot.margin = unit(c(1, 1, 1, 1), "cm") # 
  )
######################################
######################################
######################################
######################################
######################################
######################################
###### 
# 
data <- read.csv("~/Desktop/Herbivore-Plant.csv")

# 
data_cleaned <- data[, c("Hetbivore", "Plant")]

# 
data_cleaned$Hetbivore <- factor(data_cleaned$Hetbivore, levels = unique(data_cleaned$Hetbivore))

# 
data_cleaned$Color <- ifelse(data_cleaned$Hetbivore %in% c("Sp1", "Sp2", "Sp3", "Sp4", "Sp5", "Sp6"), "red", "lightgray")

# 
library(ggplot2)

# 
ggplot(data_cleaned, aes(x = Hetbivore, y = Plant, fill = Color)) +
  geom_bar(stat = "identity", color = "white", show.legend = FALSE) +  # 
  scale_fill_identity() +  # 
  labs(x = "Herbivore", y = "Plant", title = "Plant Biomass Across Herbivore Species") +
  scale_y_continuous(expand = c(0, 0),limits = c(0, 25), breaks = seq(0, 25, by = 5)) +  # 
  theme_minimal() +
  theme(
    panel.grid = element_blank(),  # 
    axis.line.y = element_line(color = "black"),  # 
    axis.line.x = element_blank(),  # 
    axis.ticks.x = element_line(color = "black"),  # 
    axis.ticks.y = element_line(color = "black"),  #
    axis.text.x = element_text(angle = 45, hjust = 1, size = 14),  # 
    axis.text.y = element_text(size = 14),  # 
    axis.title.x = element_text(size = 16),  # 
    axis.title.y = element_text(size = 16),  # 
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)  # 
  )
#############################################
# 
library(ggplot2)
library(dplyr)

# 
data <- read.csv("~/Desktop//Taxa-Abundance.csv")

# 
data_cleaned <- data %>%
  select(Taxa, Abundance) %>%
  filter(!is.na(Abundance))

# 
summary_data <- data_cleaned %>%
  group_by(Taxa) %>%
  summarise(
    Mean = mean(Abundance),
    SE = sd(Abundance) / sqrt(n())
  )

# 
color_mapping <- c(
  "Heteroptera" = "red",
  "Cicadellidae" = "red",
  "Orthoptera" = "lightgray",
  "Curculionidae" = "lightgray",
  "Chrysomelidae" = "lightgray"
)

# 
summary_data$Taxa <- factor(summary_data$Taxa, levels = c("Heteroptera", "Cicadellidae", "Orthoptera", "Curculionidae", "Chrysomelidae"))
data_cleaned$Taxa <- factor(data_cleaned$Taxa, levels = c("Heteroptera", "Cicadellidae", "Orthoptera", "Curculionidae", "Chrysomelidae"))

# 
y_max <- max(data_cleaned$Abundance) + 5  # 

# 
ggplot(summary_data, aes(x = Taxa, y = Mean, fill = Taxa)) +
  geom_bar(stat = "identity", color = "white", show.legend = FALSE) +  # 
  scale_fill_manual(values = color_mapping, guide = "none") +  # 
  geom_errorbar(aes(ymin = Mean - SE, ymax = Mean + SE), width = 0.1, size=1,color = "black") +  # 
  geom_jitter(data = data_cleaned, aes(x = Taxa, y = Abundance), shape=21,fill = "lightgray", alpha = 1, width = 0.2,size=2, show.legend = FALSE) +  # 
  labs(x = "Taxa", y = "Mean ± SE", title = "Abundance Across Taxa") +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 800), breaks = seq(0, 800, by = 200)) +  # 
  theme_minimal() +
  theme(
    panel.grid = element_blank(),  # 
    axis.line.y = element_line(color = "black"),  # 
    axis.line.x = element_blank(),  # 
    axis.ticks.x = element_line(color = "black",size=1),  # 
    axis.ticks.y = element_line(color = "black"),  # 
    axis.text.x = element_text(angle = 45, hjust = 1, size = 14),  # 
    axis.text.y = element_text(size = 14),  # 
    axis.title.x = element_text(size = 16),  # 
    axis.title.y = element_text(size = 16),  # 
    axis.ticks.length = unit(2, "mm"), # 
    plot.title = element_text(size = 18, face = "bold", hjust = 0.5)  # 
  )



# 
library(ggplot2)
library(dplyr)
library(ggpubr)  # 

# 
data <- read.csv("~/Desktop/Size-diversity.csv")

#
data <- data %>%
  filter(!is.na(Mean.S.D.), !is.na(Group)) %>%  #  
  mutate(Mean.S.D. = as.numeric(Mean.S.D.))  # 

# 
data$Group <- factor(data$Group, levels = c("LH", "HH"))  # 

# 
comparisons <- list(c("LH", "HH"))  # 

# 
ggplot(data, aes(x = Group, y = Mean.S.D.)) +
  geom_boxplot(outlier.color = "white", fill = "white", color = "black", width = 0.7) +  # 
  geom_jitter(width = 0.15, size=1.5,alpha = 0.8, color = "gray") +  # 
  stat_summary(fun = mean, geom = "point", size = 4, color = "red") +  # 
  stat_compare_means(comparisons = comparisons, method = "t.test", label = "p.signif", size = 8) +  # 
  labs(x = "", y = "Size diversity", title = "") +
  theme_minimal() +
  theme(
    panel.grid = element_blank(),  # 
    axis.line.y = element_line(color = "black", size = 0.5),  # 
    axis.line.x = element_line(color = "black", size = 0.5),  # 
    axis.ticks.y = element_line(color = "black", size = 0.5),  # 
    axis.ticks.x = element_line(color = "black", size = 0.5),  # 
    axis.text.x = element_text(size = 16, angle = 45, hjust = 1),  # 
    axis.text.y = element_text(size = 16),  # 
    axis.ticks.length = unit(2, "mm"), # 
    axis.title.x = element_text(size = 18, face = "bold"),  # 
    axis.title.y = element_text(size = 18, face = "bold"),  # 
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5)  # 
  ) +
  scale_y_continuous(limits = c(0, 1.6), breaks = seq(0, 1.6, by = 0.3))  # 
######################################
######################################
###############################################
#############################################
#############################################
#############################################
# 
#############################################
library(lmerTest)   # 
library(lme4)       # 
library(glmm.hp)
library(performance)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)
library(patchwork)

# 
dat <- read.csv(file.choose(), header = TRUE, check.names = FALSE)
names(dat) <- make.names(names(dat), unique = TRUE)

# 
pred_vars <- c("SCC.size","Directed.connectance","Canopy.complexity",
               "Modularity","Nestedness","Soil.complexity")
rand_col  <- "Block"
responses <- c("AUC","Error.sensitivity","Attack.sensitivity")

# 
miss <- setdiff(c(pred_vars, responses, rand_col), names(dat))
if (length(miss) > 0) stop("数据缺少列：", paste(miss, collapse = ", "))

# 
minmax <- function(x){
  if (!is.numeric(x)) return(x)
  r <- range(x, na.rm = TRUE)
  if (!is.finite(diff(r)) || diff(r) == 0) return(ifelse(is.na(x), NA, 0.5))
  (x - r[1]) / (r[2] - r[1])
}
dat_std <- dat
num_cols <- names(dat_std)[sapply(dat_std, is.numeric)]
num_cols <- setdiff(num_cols, rand_col)
dat_std[num_cols] <- lapply(dat_std[num_cols], minmax)
resp <- "AUC"

# 1) 
d <- dat_std %>% select(all_of(c(resp, pred_vars, rand_col))) %>% drop_na()
d <- as.data.frame(d)

# 2) 
rhs <- paste(pred_vars, collapse = " + ")
fml <- as.formula(paste0(resp, " ~ ", rhs, " + (1|", rand_col, ")"))
m_orig <- lmer(fml, data = d, REML = FALSE,
               control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))

r2  <- performance::r2_nakagawa(m_orig)
ttl_auc <- sprintf("[AUC]  Marginal R²: %.3f   |   Conditional R²: %s",
                   as.numeric(r2$R2_marginal),
                   ifelse(is.na(r2$R2_conditional), "NA", sprintf("%.3f", r2$R2_conditional)))

# 3) 
safe_x <- paste0("x", seq_along(pred_vars))
d_hp <- d
for (i in seq_along(pred_vars)) names(d_hp)[names(d_hp) == pred_vars[i]] <- safe_x[i]
names(d_hp)[names(d_hp) == resp] <- "y"
d_hp <- as.data.frame(d_hp)

rhs_hp <- paste(safe_x, collapse = " + ")
fml_hp <- as.formula(paste0("y ~ ", rhs_hp, " + (1|", rand_col, ")"))
m_hp <- lme4::lmer(fml_hp, data = d_hp, REML = FALSE,   # 
                   control = lme4::lmerControl(optimizer = "bobyqa",
                                               optCtrl = list(maxfun = 2e5)))

grp_names <- paste0("G", seq_along(safe_x))
iv_hp <- setNames(lapply(safe_x, c), grp_names)

fg <- glmm.hp(m_hp, iv = iv_hp)

part_auc <- as.data.frame(fg$hierarchical.partitioning) %>%
  rownames_to_column("Group") %>%
  transmute(Group, I_perc = `I.perc(%)`) %>%
  left_join(tibble(Group = grp_names, Variable = pred_vars), by = "Group") %>%
  select(Variable, I_perc) %>%
  arrange(desc(I_perc))

resp <- "Error.sensitivity"

d <- dat_std %>% select(all_of(c(resp, pred_vars, rand_col))) %>% drop_na()
d <- as.data.frame(d)

rhs <- paste(pred_vars, collapse = " + ")
fml <- as.formula(paste0(resp, " ~ ", rhs, " + (1|", rand_col, ")"))
m_orig <- lmer(fml, data = d, REML = FALSE,
               control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))

r2  <- performance::r2_nakagawa(m_orig)
ttl_err <- sprintf("[Error.sensitivity]  Marginal R²: %.3f   |   Conditional R²: %s",
                   as.numeric(r2$R2_marginal),
                   ifelse(is.na(r2$R2_conditional), "NA", sprintf("%.3f", r2$R2_conditional)))

safe_x <- paste0("x", seq_along(pred_vars))
d_hp <- d
for (i in seq_along(pred_vars)) names(d_hp)[names(d_hp) == pred_vars[i]] <- safe_x[i]
names(d_hp)[names(d_hp) == resp] <- "y"
d_hp <- as.data.frame(d_hp)

rhs_hp <- paste(safe_x, collapse = " + ")
fml_hp <- as.formula(paste0("y ~ ", rhs_hp, " + (1|", rand_col, ")"))
m_hp <- lme4::lmer(fml_hp, data = d_hp, REML = FALSE,
                   control = lme4::lmerControl(optimizer = "bobyqa",
                                               optCtrl = list(maxfun = 2e5)))

grp_names <- paste0("G", seq_along(safe_x))
iv_hp <- setNames(lapply(safe_x, c), grp_names)

fg <- glmm.hp(m_hp, iv = iv_hp)

part_err <- as.data.frame(fg$hierarchical.partitioning) %>%
  rownames_to_column("Group") %>%
  transmute(Group, I_perc = `I.perc(%)`) %>%
  left_join(tibble(Group = grp_names, Variable = pred_vars), by = "Group") %>%
  select(Variable, I_perc) %>%
  arrange(desc(I_perc))


resp <- "Attack.sensitivity"

d <- dat_std %>% select(all_of(c(resp, pred_vars, rand_col))) %>% drop_na()
d <- as.data.frame(d)

rhs <- paste(pred_vars, collapse = " + ")
fml <- as.formula(paste0(resp, " ~ ", rhs, " + (1|", rand_col, ")"))
m_orig <- lmer(fml, data = d, REML = FALSE,
               control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))

r2  <- performance::r2_nakagawa(m_orig)
ttl_atk <- sprintf("[Attack.sensitivity]  Marginal R²: %.3f   |   Conditional R²: %s",
                   as.numeric(r2$R2_marginal),
                   ifelse(is.na(r2$R2_conditional), "NA", sprintf("%.3f", r2$R2_conditional)))

safe_x <- paste0("x", seq_along(pred_vars))
d_hp <- d
for (i in seq_along(pred_vars)) names(d_hp)[names(d_hp) == pred_vars[i]] <- safe_x[i]
names(d_hp)[names(d_hp) == resp] <- "y"
d_hp <- as.data.frame(d_hp)

rhs_hp <- paste(safe_x, collapse = " + ")
fml_hp <- as.formula(paste0("y ~ ", rhs_hp, " + (1|", rand_col, ")"))
m_hp <- lme4::lmer(fml_hp, data = d_hp, REML = FALSE,
                   control = lme4::lmerControl(optimizer = "bobyqa",
                                               optCtrl = list(maxfun = 2e5)))

grp_names <- paste0("G", seq_along(safe_x))
iv_hp <- setNames(lapply(safe_x, c), grp_names)

fg <- glmm.hp(m_hp, iv = iv_hp)

part_atk <- as.data.frame(fg$hierarchical.partitioning) %>%
  rownames_to_column("Group") %>%
  transmute(Group, I_perc = `I.perc(%)`) %>%
  left_join(tibble(Group = grp_names, Variable = pred_vars), by = "Group") %>%
  select(Variable, I_perc) %>%
  arrange(desc(I_perc))


# 
var_labels <- c(
  "Directed.connectance" = "Directed connectance",
  "Modularity" = "Modularity",
  "SCC.size" = "SCC size",
  "Canopy.complexity" = "Canopy web interactions",
  "Soil.complexity" = "Soil web interactions",
  "Nestedness" = "Nestedness"
)

# ===== AUC =====
part_auc$Variable_label <- var_labels[part_auc$Variable]
p_auc <- ggplot(part_auc, aes(x = I_perc, y = reorder(Variable_label, I_perc))) +
  geom_col(width = 0.7, color = NA, fill = "gray70") +  # 
  geom_text(aes(label = sprintf("%.1f%%", I_perc)), 
            hjust = -0.15, size = 5, color = "black") +  # 
  labs(x = "Percentage contribution", y = NULL) +
  scale_x_continuous(limits = c(0, 50), breaks = seq(0, 50, 10), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, max(50, max(part_auc$I_perc, na.rm = TRUE) * 1.1))) +
  theme_bw(base_size = 18) +
  theme(
    plot.title = element_blank(),
    panel.grid.major.y = element_line(color = "grey85", size = 0.4),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 0.8),
    axis.ticks = element_line(color = "black"),
    axis.text = element_text(size = 12, color = "black"),        # 
    axis.title.x = element_text(size = 12, face = "bold", color = "black")  # 
  )

# ===== Error.sensitivity =====
part_err$Variable_label <- var_labels[part_err$Variable]
p_err <- ggplot(part_err, aes(x = I_perc, y = reorder(Variable_label, I_perc))) +
  geom_col(width = 0.7, color = NA, fill = "gray70") +
  geom_text(aes(label = sprintf("%.1f%%", I_perc)), 
            hjust = -0.15, size = 5, color = "black") +
  labs(x = "Percentage contribution", y = NULL) +
  scale_x_continuous(limits = c(0, 50), breaks = seq(0, 50, 10), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, max(50, max(part_err$I_perc, na.rm = TRUE) * 1.1))) +
  theme_bw(base_size = 18) +
  theme(
    plot.title = element_blank(),
    panel.grid.major.y = element_line(color = "grey85", size = 0.4),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 0.8),
    axis.ticks = element_line(color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    axis.title.x = element_text(size = 12, face = "bold", color = "black")
  )

# ===== Attack.sensitivity =====
part_atk$Variable_label <- var_labels[part_atk$Variable]
p_atk <- ggplot(part_atk, aes(x = I_perc, y = reorder(Variable_label, I_perc))) +
  geom_col(width = 0.7, color = NA, fill = "gray70") +
  geom_text(aes(label = sprintf("%.1f%%", I_perc)), 
            hjust = -0.15, size = 5, color = "black") +
  labs(x = "Percentage contribution", y = NULL) +
  scale_x_continuous(limits = c(0, 50), breaks = seq(0, 50, 10), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0, max(50, max(part_atk$I_perc, na.rm = TRUE) * 1.1))) +
  theme_bw(base_size = 18) +
  theme(
    plot.title = element_blank(),
    panel.grid.major.y = element_line(color = "grey85", size = 0.4),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 0.8),
    axis.ticks = element_line(color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    axis.title.x = element_text(size = 12, face = "bold", color = "black")
  )


#############################################
#
#############################################

p_total <- ggplot(part_summary,
                  aes(x = Total_I, y = reorder(Variable_label, Total_I))) +
  geom_col(width = 0.7, fill = "gray70", color = NA) +  # 
  geom_text(aes(label = sprintf("%.1f%%", Total_I)), 
            hjust = -0.15, size = 5, color = "black") +
  labs(x = "Total percentage contribution", y = NULL) +
  scale_x_continuous(
    limits = c(0, max(100, max(part_summary$Total_I) * 1.1)),
    breaks = seq(0, 100, 20), expand = c(0, 0)
  ) +
  theme_bw(base_size = 18) +
  theme(
    plot.title = element_text(hjust = 0.5, size = 12, face = "bold", color = "black"),
    axis.text = element_text(size = 12, color = "black"),
    axis.title.x = element_text(size = 12, face = "bold", color = "black"),
    panel.grid.major.y = element_line(color = "grey85", size = 0.4),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 0.8),
    axis.ticks = element_line(color = "black")
  )
final_plot <- patchwork::wrap_plots(
  list(p_auc, p_err, p_atk, p_total),
  ncol = 2, byrow = TRUE
)
print(final_plot)
##############library(dplyr)
library(tidyr)
library(brms)
library(tidybayes)
library(ggplot2)

## 
dat_raw <- read.csv("~/Desktop/fixed.extinction.csv")

# 
dat_raw$NO        <- factor(dat_raw$NO,
                            levels = c("LH", "HH", "ED", "NG"))
dat_raw$Treatment <- factor(dat_raw$Treatment,
                            levels = c("Random", "Sorted"))

##
meta_rr <- dat_raw %>%
  group_by(plot.ID, NO, Treatment) %>%
  summarise(
    Value = mean(Value, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  # 
  tidyr::pivot_wider(
    names_from  = Treatment,
    values_from = Value
  ) %>%
  # 
  filter(!is.na(Random), !is.na(Sorted)) %>%
  # 
  mutate(
    RR   = Sorted / Random,
    lnRR = log(RR)
  )

## 
brm_rr <- brm(
  lnRR ~ NO - 1 + (1 | plot.ID),
  data   = meta_rr,
  family = gaussian(),
  iter   = 10000,
  warmup = 1000,
  chains = 4,
  cores  = 4,
  seed   = 14,
  prior  = c(prior(cauchy(0, 1), class = "sd")),
  control = list(adapt_delta = 0.99)
)

summary(brm_rr)

## 
post_rr <- posterior_samples(brm_rr, pars = "^b_")

# 
colnames(post_rr) <- gsub("^b_NO", "", colnames(post_rr))

dt_rr <- post_rr %>%
  pivot_longer(cols = everything(),
               names_to = "NO", values_to = "lnRR")

# 
dt_rr$NO <- factor(dt_rr$NO, levels = c("LH", "HH", "ED", "NG"))

## 
## 
## 
library(dplyr)
library(ggplot2)

# 
summ_ci <- dt_rr %>%
  group_by(NO) %>%
  summarise(
    mean = mean(lnRR),
    l95  = quantile(lnRR, 0.025),
    u95  = quantile(lnRR, 0.975),
    l80  = quantile(lnRR, 0.10),
    u80  = quantile(lnRR, 0.90),
    l50  = quantile(lnRR, 0.25),
    u50  = quantile(lnRR, 0.75),
    .groups = "drop"
  )

# 
summ_long <- bind_rows(
  summ_ci %>% transmute(NO, mean, ci = "95%", xmin = l95, xmax = u95),
  summ_ci %>% transmute(NO, mean, ci = "80%", xmin = l80, xmax = u80),
  summ_ci %>% transmute(NO, mean, ci = "50%", xmin = l50, xmax = u50)
)

# 
summ_long$ci <- factor(summ_long$ci, levels = c("95%", "80%", "50%"))

# ci 
summ_long$ci <- factor(summ_long$ci, levels = c("95%", "80%", "50%"))

# ci 
summ_long$ci <- factor(summ_long$ci, levels = c("95%", "80%", "50%"))

p <- ggplot() +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5) +
  
  ## 1）
  geom_errorbarh(
    data = summ_long,
    aes(y = NO, xmin = xmin, xmax = xmax, colour = ci),
    height   = 0,
    linewidth = 5
  ) +
  
  ## 2）
  geom_errorbarh(
    data = summ_long,
    aes(y = NO, xmin = xmin, xmax = xmax, size = ci),
    height      = 0,
    colour      = "black",
    show.legend = FALSE
  ) +
  
  ## 
  geom_point(
    data = summ_ci,
    aes(y = NO, x = mean),
    size   = 5,
    colour = "black"
  ) +
  
  ## 
  scale_colour_manual(
    name   = "Credible interval",
    values = c("95%" = "lightgray",
               "80%" = "gray",
               "50%" = "#777")
  ) +
  
  ## 
  scale_size_manual(
    values = c("95%" = 1,
               "80%" = 1.5,
               "50%" = 2)
  ) +
  
  ##
  scale_y_discrete(
    labels = c(
      "NG" = "Intact grassland",
      "ED" = "Extremely degraded grassland",
      "HH" = "Restoration grassland with\nhigh SNH cover",
      "LH" = "Restoration grassland with\nlow SNH cover"
    )
  ) +
  
  labs(
    x = "",
    y = ""
  ) +
  theme_classic() +
  theme(
    text       = element_text(size = 18, colour = "black"),   # 
    axis.text  = element_text(size = 16, colour = "black"),
    axis.title = element_text(size = 18, colour = "black"),
    legend.title = element_text(size = 16, colour = "black"),
    legend.text  = element_text(size = 14, colour = "black"),
    legend.position = "top"
  )

print(p)

ggsave("Meta_lnRR_Sorted_vs_Random_by_NO_band_line.pdf",
       p, width = 11, height = 13, units = "cm", dpi = 800)