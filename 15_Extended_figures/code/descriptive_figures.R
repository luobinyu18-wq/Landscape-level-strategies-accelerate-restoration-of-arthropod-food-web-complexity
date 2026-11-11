
run_landscape_distribution <- function(dat, output_dir) {
  require_packages(c("ggplot2", "tidyr"))
  columns <- c("Age", "All", "Nature", "Shrub", "River")
  d <- tidyr::pivot_longer(dat, cols = tidyselect::all_of(columns), names_to = "Variable", values_to = "Value")
  p <- ggplot2::ggplot(d, ggplot2::aes(Value)) +
    ggplot2::geom_histogram(bins = 10, colour = "black", fill = "grey70") +
    ggplot2::facet_wrap(~Variable, scales = "free", nrow = 1) +
    ggplot2::theme_classic(base_size = 11) + ggplot2::labs(x = "Value", y = "Number of plots")
  save_extended_plot(p, output_dir, "Supplementary_Figure_1", 12, 3)
}

run_order_figure <- function(input_dir, output_dir) {
  require_packages(c("ggplot2", "patchwork"))
  raw_file <- file.path(input_dir, "..", "..", "00_Raw_arthropods", "data",
                        "Arthropod_abundance_body_length.csv")
  raw <- read.csv(raw_file, stringsAsFactors = FALSE, check.names = FALSE)
  taxonomy <- read_extended_input(input_dir, "Taxon-orders.csv", c("Taxon_ID", "Taxon_name", "Order"))
  total_columns <- grep("_Total$", names(raw), value = TRUE)
  stopifnot(length(total_columns) == 70L, !anyDuplicated(raw$Taxon_ID),
            !anyDuplicated(taxonomy$Taxon_ID))
  counts <- as.matrix(raw[total_columns])
  storage.mode(counts) <- "numeric"
  stopifnot(all(is.na(counts) | (is.finite(counts) & counts >= 0 & counts == round(counts))))
  matched <- match(raw$Taxon_ID, taxonomy$Taxon_ID)
  stopifnot(!anyNA(matched))
  stopifnot(identical(raw[["Taxon name"]], taxonomy$Taxon_name[matched]))
  order_names <- taxonomy$Order[matched]
  stopifnot(!anyNA(order_names), all(nzchar(trimws(order_names))))
  totals <- rowSums(counts, na.rm = TRUE)
  records <- data.frame(Taxa = order_names, Richness = as.integer(totals > 0), Abundance = totals)
  orders <- stats::aggregate(cbind(Richness, Abundance) ~ Taxa, data = records, FUN = sum)
  orders <- orders[orders$Richness > 0, , drop = FALSE]
  stopifnot(sum(orders$Richness) == sum(totals > 0),
            sum(orders$Abundance) == sum(counts, na.rm = TRUE))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(orders, file.path(output_dir, "Order-level.csv"), row.names = FALSE)
  plots <- lapply(c("Richness", "Abundance"), function(response) {
    d <- data.frame(Taxa = orders$Taxa, value = orders[[response]])
    d$Taxa <- factor(d$Taxa, levels = d$Taxa[order(d$value, d$Taxa)])
    d$highlight <- ifelse(d$Taxa %in% c("Hymenoptera", "Diptera"), "#EF3023", "lightgrey")
    ggplot2::ggplot(d, ggplot2::aes(Taxa, value, fill = highlight)) +
      ggplot2::geom_col(width = 0.9) + ggplot2::coord_flip() +
      ggplot2::scale_fill_identity() +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.05))) +
      ggplot2::theme_classic(base_size = 13, base_family = "Helvetica") +
      ggplot2::theme(axis.line.y = ggplot2::element_blank(),
                     axis.ticks.y = ggplot2::element_blank(),
                     axis.text = ggplot2::element_text(colour = "black"),
                     plot.margin = ggplot2::margin(8, 10, 8, 8)) +
      ggplot2::labs(x = if (response == "Richness") "Taxa" else NULL, y = response)
  })
  save_extended_plot(patchwork::wrap_plots(plots, ncol = 2), output_dir,
                     "Supplementary_Figure_7", 10, 10 * 813 / 1379)
  invisible(orders)
}

run_taxonomic_figures <- function(input_dir, output_dir) {
  require_packages(c("ggplot2", "patchwork"))
  run_order_figure(input_dir, output_dir)
  plants <- read_extended_input(input_dir, "Herbivore-Plant.csv", c("Hetbivore", "Plant"))
  plants$Hetbivore <- factor(plants$Hetbivore, levels = unique(plants$Hetbivore))
  plants$highlight <- ifelse(plants$Hetbivore %in% paste0("Sp", 1:6), "red", "lightgrey")
  p1 <- ggplot2::ggplot(plants, ggplot2::aes(Hetbivore, Plant, fill = highlight)) +
    ggplot2::geom_col(colour = "white") + ggplot2::scale_fill_identity() +
    ggplot2::labs(x = "Herbivore", y = "Number of plant taxa") + ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  abundance <- read_extended_input(input_dir, "Taxa-Abundance.csv", c("Taxa", "Abundance"))
  abundance <- abundance[!is.na(abundance$Abundance), c("Taxa", "Abundance")]
  taxa <- c("Heteroptera", "Cicadellidae", "Orthoptera", "Curculionidae", "Chrysomelidae")
  stopifnot(all(abundance$Taxa %in% taxa))
  abundance$Taxa <- factor(abundance$Taxa, levels = taxa)
  summary <- do.call(rbind, lapply(split(abundance$Abundance, abundance$Taxa), function(x) {
    data.frame(n = length(x), Mean = mean(x), SE = stats::sd(x) / sqrt(length(x)))
  }))
  summary$Taxa <- factor(rownames(summary), levels = taxa)
  colours <- c(Heteroptera = "red", Cicadellidae = "red", Orthoptera = "lightgrey",
               Curculionidae = "lightgrey", Chrysomelidae = "lightgrey")
  p2 <- ggplot2::ggplot(summary, ggplot2::aes(Taxa, Mean, fill = Taxa)) +
    ggplot2::geom_col(colour = "white", show.legend = FALSE) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = Mean - SE, ymax = Mean + SE), width = 0.1) +
    ggplot2::geom_point(data = abundance, ggplot2::aes(Taxa, Abundance), inherit.aes = FALSE,
      position = ggplot2::position_jitter(width = 0.2, height = 0, seed = 20260923), colour = "grey60", size = 1.5) +
    ggplot2::scale_fill_manual(values = colours) + ggplot2::theme_classic(base_size = 11) +
    ggplot2::labs(x = NULL, y = "Abundance (mean ± s.e.)") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(summary, file.path(output_dir, "herbivore_abundance_summary.csv"), row.names = FALSE)
  save_extended_plot(patchwork::wrap_plots(p1, p2, ncol = 2), output_dir, "Supplementary_Figure_6", 12, 5)
}

run_auc_parameter_response <- function(dat, predictor, offset, output_dir, figure_name, save_figure = TRUE) {
  require_packages(c("ggplot2", "MASS"))
  stopifnot(predictor %in% c("Extinction_threshold", "Rewiring_threshold"))
  check_numeric(dat, c(predictor, "AUC"), allow_na = TRUE)
  d <- dat[complete.cases(dat[c(predictor, "AUC")]), c(predictor, "AUC")]
  names(d) <- c("original_x", "AUC")
  d$x <- d$original_x + offset
  stopifnot(nrow(d) > 2L, all(d$x > 0))
  
  model <- stats::nls(AUC ~ a + b * log(x), data = d, start = list(a = 0, b = 1))
  new <- data.frame(x = seq(min(d$x), max(d$x), length.out = 100))
  new$original_x <- new$x - offset
  new$fit <- stats::predict(model, newdata = new)
  set.seed(20260923)
  draws <- MASS::mvrnorm(1000, mu = coef(model), Sigma = vcov(model))
  curves <- apply(draws, 1, function(p) p["a"] + p["b"] * log(new$x))
  new$lower <- apply(curves, 1, quantile, probs = 0.025)
  new$upper <- apply(curves, 1, quantile, probs = 0.975)
  sm <- summary(model)
  r2 <- 1 - sum(resid(model)^2) / sum((d$AUC - mean(d$AUC))^2)
  coefficients <- as.data.frame(sm$parameters)
  coefficients$term <- rownames(coefficients)
  coefficients$predictor <- predictor; coefficients$offset <- offset
  coefficients$n <- nrow(d); coefficients$r_squared <- r2
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(coefficients, file.path(output_dir, paste0(figure_name, "_coefficients.csv")), row.names = FALSE)
  write.csv(new, file.path(output_dir, paste0(figure_name, "_curve.csv")), row.names = FALSE)
  p <- ggplot2::ggplot(d, ggplot2::aes(original_x, AUC)) +
    ggplot2::geom_point(position = ggplot2::position_jitter(width = 0, height = 0.01, seed = 20260923), size = 1.3) +
    ggplot2::geom_ribbon(data = new, ggplot2::aes(original_x, ymin = lower, ymax = upper),
      inherit.aes = FALSE, fill = "grey70", alpha = 0.5) +
    ggplot2::geom_line(data = new, ggplot2::aes(original_x, fit), inherit.aes = FALSE, colour = "red") +
    ggplot2::theme_classic(base_size = 12) + ggplot2::labs(y = "AUC",
      x = if (predictor == "Extinction_threshold") "Extinction threshold" else "Rewiring probability")
  if (save_figure) save_extended_plot(p, output_dir, figure_name, 6, 5)
  invisible(list(model = model, plot = p))
}

run_current_auc_figures <- function(root, input, output_dir) {
  require_packages(c("ggplot2", "patchwork", "MASS"))
  robustness_root <- normalizePath(file.path(root, "..", "13_Robustness"), mustWork = TRUE)
  helpers <- new.env(parent = globalenv())
  sys.source(file.path(robustness_root, "code", "common.R"), envir = helpers)
  
  
  simulation <- helpers$validate_simulation(robustness_root, input, minimum_nsim = 1000L)
  for (scenario in c("fixed_rewiring", "fixed_extinction")) {
    d <- simulation[simulation$scenario == scenario, ]
    predictor <- if (scenario == "fixed_rewiring") "Extinction_threshold" else "Rewiring_threshold"
    field <- if (scenario == "fixed_rewiring") "extinction_threshold" else "rewiring_prob"
    offset <- if (scenario == "fixed_rewiring") 0.0001 else 0.02
    stem <- if (scenario == "fixed_rewiring") "Supplementary_Figure_10" else "Supplementary_Figure_11"
    plots <- list()
    for (strategy in c("random", "sorted")) {
      table <- data.frame(x = d[[field]], AUC = d[[paste0(strategy, "_mean")]])
      names(table)[1] <- predictor
      result <- run_auc_parameter_response(table, predictor, offset, output_dir,
        paste0(stem, "_", strategy), save_figure = FALSE)
      plots[[strategy]] <- result$plot + ggplot2::labs(title = if (strategy == "random") "Random loss" else "Ranked loss")
    }
    save_extended_plot(patchwork::wrap_plots(plots, ncol = 2), output_dir, stem, 11, 5)
  }
}
