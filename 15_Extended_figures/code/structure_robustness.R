
run_structure_relationships <- function(dat, output_dir) {
  require_packages(c("ggplot2", "patchwork"))
  variables <- c(structural_variables, robustness_variables)
  check_numeric(dat, variables, allow_na = TRUE)
  scaled <- dat
  scaled[variables] <- lapply(dat[variables], minmax_extended)
  plots <- list(); results <- list()
  for (predictor in structural_variables) for (response in robustness_variables) {
    d <- scaled[complete.cases(scaled[c(predictor, response)]), c(predictor, response)]
    names(d) <- c("x", "y")
    model <- stats::lm(y ~ x, data = d)
    sm <- summary(model); p_value <- sm$coefficients["x", "Pr(>|t|)"]
    key <- paste(predictor, response, sep = "_")
    results[[key]] <- data.frame(predictor, response, n = nrow(d),
      slope = unname(coef(model)["x"]), statistic = sm$coefficients["x", "t value"],
      df = df.residual(model), p_value, r_squared = sm$r.squared)
    plots[[key]] <- ggplot2::ggplot(d, ggplot2::aes(x, y)) +
      ggplot2::geom_point(colour = "grey60", size = 1.5) +
      ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = p_value < 0.05,
        colour = "red", linetype = if (p_value < 0.05) "solid" else "dashed", linewidth = 0.6) +
      ggplot2::annotate("text", x = Inf, y = -Inf, hjust = 1.1, vjust = -0.4, size = 3,
        label = sprintf("P = %.3g\nR² = %.3g", p_value, sm$r.squared)) +
      ggplot2::labs(x = attribute_labels[predictor], y = attribute_labels[response]) +
      ggplot2::theme_classic(base_size = 10)
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(do.call(rbind, results), file.path(output_dir, "structure_relationships.csv"), row.names = FALSE)
  save_extended_plot(patchwork::wrap_plots(plots, ncol = 3), output_dir, "Supplementary_Figure_8", 10, 16)
  invisible(results)
}

run_hierarchical_partitioning <- function(dat, output_dir) {
  require_packages(c("lme4", "glmm.hp", "performance", "ggplot2", "patchwork"))
  variables <- c(structural_variables, robustness_variables)
  check_numeric(dat, variables, allow_na = TRUE)
  dat$Block <- factor(dat$Block)
  scaled <- dat
  scaled[variables] <- lapply(dat[variables], minmax_extended)
  partitions <- list(); coefficients <- list(); diagnostics <- list(); plots <- list()
  for (response in robustness_variables) {
    d <- scaled[complete.cases(scaled[c(response, structural_variables, "Block")]),
                c(response, structural_variables, "Block")]
    form <- stats::as.formula(paste(response, "~", paste(structural_variables, collapse = " + "), "+ (1 | Block)"))
    model <- lme4::lmer(form, data = d, REML = FALSE,
      control = lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
    r2 <- performance::r2_nakagawa(model)
    coefficient_table <- as.data.frame(coef(summary(model)))
    coefficient_table$term <- rownames(coefficient_table)
    coefficient_table$response <- response
    coefficients[[response]] <- coefficient_table
    diagnostics[[response]] <- data.frame(response, n = nrow(d), counties = nlevels(droplevels(d$Block)),
      singular = lme4::isSingular(model), marginal_R2 = as.numeric(r2$R2_marginal),
      conditional_R2 = as.numeric(r2$R2_conditional),
      convergence_message = paste(model@optinfo$conv$lme4$messages, collapse = "; "))

    
    safe <- paste0("x", seq_along(structural_variables)); groups <- paste0("G", seq_along(safe))
    hp_data <- d
    names(hp_data)[match(structural_variables, names(hp_data))] <- safe
    names(hp_data)[names(hp_data) == response] <- "y"
    hp_form <- stats::as.formula(paste("y ~", paste(safe, collapse = " + "), "+ (1 | Block)"))
    hp_model <- lme4::lmer(hp_form, data = hp_data, REML = FALSE,
      control = lme4::lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5)))
    
    
    hp_model@call$formula <- hp_form
    hp_model@call$data <- hp_data
    hp <- glmm.hp::glmm.hp(hp_model, iv = setNames(lapply(safe, c), groups))
    table <- as.data.frame(hp$hierarchical.partitioning)
    stopifnot("I.perc(%)" %in% names(table), all(groups %in% rownames(table)))
    part <- data.frame(response, predictor = structural_variables,
      percentage_contribution = table[groups, "I.perc(%)"])
    partitions[[response]] <- part
    plots[[response]] <- ggplot2::ggplot(part,
      ggplot2::aes(percentage_contribution, reorder(predictor, percentage_contribution))) +
      ggplot2::geom_col(fill = "grey70", width = 0.7) +
      ggplot2::scale_y_discrete(labels = attribute_labels) +
      ggplot2::labs(x = "Percentage contribution", y = NULL, title = attribute_labels[response]) +
      ggplot2::theme_classic(base_size = 11)
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(do.call(rbind, partitions), file.path(output_dir, "hierarchical_partitioning.csv"), row.names = FALSE)
  write.csv(do.call(rbind, coefficients), file.path(output_dir, "mixed_model_coefficients.csv"), row.names = FALSE)
  write.csv(do.call(rbind, diagnostics), file.path(output_dir, "mixed_model_diagnostics.csv"), row.names = FALSE)
  save_extended_plot(patchwork::wrap_plots(plots, ncol = 1), output_dir, "Supplementary_Figure_9", 7, 10)
  invisible(partitions)
}
