


run_cover_effects <- function(dat, output_dir, fit = FALSE) {
  packages <- c("brms", "posterior", "ggplot2", "ggdist")
  missing_packages <- packages[!vapply(packages, requireNamespace, logical(1),
                                      quietly = TRUE)]
  if (length(missing_packages)) {
    stop("Required packages are unavailable: ", paste(missing_packages, collapse = ", "),
         call. = FALSE)
  }
  if (!exists("extract_parameter_draws", mode = "function")) {
    stop("Source code/posterior_helpers.R before running cover effects.", call. = FALSE)
  }
  if (!is.logical(fit) || length(fit) != 1L || is.na(fit)) {
    stop("fit must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.character(output_dir) || length(output_dir) != 1L ||
      is.na(output_dir) || !nzchar(output_dir)) {
    stop("output_dir must be one nonempty directory path.", call. = FALSE)
  }
  response_vars <- c(
    "SCC.size", "AUC", "Error.sensitivity", "Attack.sensitivity",
    "Directed.connectance", "Modularity", "Nestedness", "Pollination",
    "PestC", "Canopy", "Canopy.complexity", "Soil", "Soil.complexity",
    "Decomposition", "Fungi_channel", "Bacteria_channel"
  )
  stopifnot(length(response_vars) == 16L, !anyDuplicated(response_vars))
  required <- c("All", "Block", response_vars)
  if (!is.data.frame(dat) || anyDuplicated(names(dat)) ||
      !all(required %in% names(dat))) {
    stop("dat must contain unique columns All, Block and all 16 response attributes.",
         call. = FALSE)
  }
  if (nrow(dat) != 50L || anyNA(dat$Block) ||
      any(!nzchar(trimws(as.character(dat$Block))))) {
    stop("This analysis requires the 50 restored plots with complete county labels.",
         call. = FALSE)
  }
  dat$Block <- droplevels(factor(dat$Block))
  if (nlevels(dat$Block) != 6L) {
    stop("Block must identify the six study counties.", call. = FALSE)
  }
  numeric_vars <- c("All", response_vars)
  good <- vapply(dat[numeric_vars], function(x) {
    is.numeric(x) && all(is.finite(x)) && stats::sd(x) > 0
  }, logical(1))
  if (!all(good)) {
    stop("Nonfinite, nonnumeric or constant columns: ",
         paste(numeric_vars[!good], collapse = ", "), call. = FALSE)
  }
  
  dat$All_z <- as.numeric(scale(dat$All))
  for (response in response_vars) {
    dat[[paste0(make.names(response), "_z")]] <- as.numeric(scale(dat[[response]]))
  }
  fit_dir <- file.path(output_dir, "fits")
  fit_paths <- setNames(file.path(fit_dir, paste0(make.names(response_vars), ".rds")),
                        response_vars)
  missing_fits <- names(fit_paths)[!file.exists(fit_paths)]
  if (!fit && length(missing_fits)) {
    stop("No sampling was performed. Missing saved fits in ", fit_dir, ": ",
         paste(missing_fits, collapse = ", "),
         ". Use fit = TRUE explicitly to fit the missing models.", call. = FALSE)
  }
  priors <- c(
    brms::set_prior("normal(0, 1)", class = "b"),
    brms::set_prior("student_t(3, 0, 2.5)", class = "Intercept"),
    brms::set_prior("exponential(1)", class = "sd"),
    brms::set_prior("exponential(1)", class = "sigma")
  )
  if (fit) dir.create(fit_dir, recursive = TRUE, showWarnings = FALSE)
  models <- list()
  posterior_rows <- list()
  effect_rows <- list()
  diagnostic_rows <- list()
  parameter_diagnostics <- list()
  source_hashes <- tools::md5sum(fit_paths[file.exists(fit_paths)])
  for (response in response_vars) {
    response_z <- paste0(make.names(response), "_z")
    formula_i <- stats::as.formula(paste0(response_z, " ~ All_z + (1 | Block)"))
    if (file.exists(fit_paths[[response]])) {
      model <- readRDS(fit_paths[[response]])
    } else {
      
      stopifnot(fit)
      model <- brms::brm(
        formula = formula_i, data = dat, family = stats::gaussian(), prior = priors,
        chains = 4, iter = 4000, warmup = 2000, cores = 4, seed = 1234
      )
      saveRDS(model, fit_paths[[response]])
    }
    if (!inherits(model, "brmsfit") || model$family$family != "gaussian" ||
        !identical(all.vars(model$formula$formula), all.vars(formula_i))) {
      stop("Saved fit does not match the specified Gaussian county model: ", response,
           call. = FALSE)
    }
    fit_columns <- c(response_z, "All_z", "Block")
    if (!all(fit_columns %in% names(model$data)) || nrow(model$data) != nrow(dat) ||
        !isTRUE(all.equal(as.numeric(model$data[[response_z]]), dat[[response_z]],
                          tolerance = 1e-12)) ||
        !isTRUE(all.equal(as.numeric(model$data$All_z), dat$All_z, tolerance = 1e-12)) ||
        !identical(as.character(model$data$Block), as.character(dat$Block))) {
      stop("Saved fit uses different standardized data or county assignments: ",
           response, call. = FALSE)
    }
    draws <- extract_parameter_draws(model, "b_All_z", regex = FALSE)
    slopes <- draws$b_All_z
    if (any(!is.finite(slopes))) stop("Nonfinite slope draws: ", response, call. = FALSE)
    posterior_rows[[response]] <- data.frame(
      Metric = response, Draw = seq_along(slopes), Slope = slopes
    )
    quantiles <- stats::quantile(slopes, c(.025, .10, .25, .50, .75, .90, .975),
                                 names = FALSE)
    effect_rows[[response]] <- data.frame(
      Response = response, Estimate = mean(slopes), Median = quantiles[4],
      CI95_low = quantiles[1], CI95_high = quantiles[7],
      CI80_low = quantiles[2], CI80_high = quantiles[6],
      CI50_low = quantiles[3], CI50_high = quantiles[5],
      Prob_gt_0 = mean(slopes > 0), Prob_lt_0 = mean(slopes < 0)
    )
    diagnostics <- as.data.frame(posterior::summarise_draws(
      posterior::as_draws_array(model), "rhat", "ess_bulk", "ess_tail"
    ))
    diagnostics$Response <- response
    parameter_diagnostics[[response]] <- diagnostics
    slope_diagnostics <- diagnostics[diagnostics$variable == "b_All_z", , drop = FALSE]
    stopifnot(nrow(slope_diagnostics) == 1L)
    finite_stat <- function(x, fun) if (any(is.finite(x))) fun(x[is.finite(x)]) else NA_real_
    nuts <- brms::nuts_params(model)
    if (!nrow(nuts) || !any(nuts$Parameter == "divergent__")) {
      stop("Saved fit does not provide divergence diagnostics: ", response, call. = FALSE)
    }
    divergences <- sum(nuts$Value[nuts$Parameter == "divergent__"])
    diagnostic_rows[[response]] <- data.frame(
      Response = response, N_plots = nrow(dat), N_counties = nlevels(dat$Block),
      N_draws = length(slopes), Slope_Rhat = slope_diagnostics$rhat,
      Slope_ESS_bulk = slope_diagnostics$ess_bulk,
      Slope_ESS_tail = slope_diagnostics$ess_tail,
      Max_Rhat = finite_stat(diagnostics$rhat, max),
      Min_ESS_bulk = finite_stat(diagnostics$ess_bulk, min),
      Min_ESS_tail = finite_stat(diagnostics$ess_tail, min),
      Undefined_Rhat_parameters = sum(!is.finite(diagnostics$rhat)),
      Divergent_transitions = divergences
    )
    models[[response]] <- model
  }

  posterior_distributions <- do.call(rbind, posterior_rows)
  summary_table <- do.call(rbind, effect_rows)
  diagnostics_table <- do.call(rbind, diagnostic_rows)
  rownames(posterior_distributions) <- rownames(summary_table) <-
    rownames(diagnostics_table) <- NULL
  groups <- c(
    Pollination = "Function channel", PestC = "Function channel",
    Decomposition = "Function channel", Fungi_channel = "Function channel",
    Bacteria_channel = "Function channel", Canopy = "Total energy flux",
    Soil = "Total energy flux", SCC.size = "Food web structure",
    Canopy.complexity = "Food web structure", Soil.complexity = "Food web structure",
    Nestedness = "Food web structure", Modularity = "Food web structure",
    Directed.connectance = "Food web structure", AUC = "Robustness",
    Attack.sensitivity = "Robustness", Error.sensitivity = "Robustness"
  )
  metric_order <- c("Soil", "Canopy", "Pollination", "PestC", "Decomposition",
                     "Fungi_channel", "Bacteria_channel", "SCC.size",
                     "Canopy.complexity", "Soil.complexity", "Nestedness",
                     "Modularity", "Directed.connectance", "AUC",
                     "Attack.sensitivity", "Error.sensitivity")
  group_levels <- c("Total energy flux", "Function channel", "Food web structure", "Robustness")
  posterior_distributions$Group <- factor(groups[posterior_distributions$Metric],
                                            levels = group_levels)
  posterior_distributions$Metric <- factor(posterior_distributions$Metric,
                                             levels = rev(metric_order))
  summary_table$Group <- factor(groups[summary_table$Response], levels = group_levels)
  summary_table$Metric <- factor(summary_table$Response, levels = rev(metric_order))
  summary_table$Direction <- ifelse(summary_table$CI95_low > 0, "Positive",
                                     ifelse(summary_table$CI95_high < 0, "Negative", "Uncertain"))
  group_colors <- c("Total energy flux" = "#006600", "Function channel" = "purple",
                    "Food web structure" = "black", "Robustness" = "sienna")
  group_fills <- c("Total energy flux" = "#A5D6A7", "Function channel" = "#D1A3FF",
                   "Food web structure" = "#D9D9D9", "Robustness" = "#D9A07B")
  labels <- c(Soil = "Ground-active energy flux", Canopy = "Canopy energy flux",
              Pollination = "Pollination channel", PestC = "Herbivory control channel",
              Decomposition = "Decomposition channel", Fungi_channel = "Fungal channel",
              Bacteria_channel = "Bacterial channel", SCC.size = "SCC size",
              Canopy.complexity = "Canopy interactions", Soil.complexity = "Ground-active interactions",
              Nestedness = "Nestedness", Modularity = "Modularity",
              Directed.connectance = "Directed connectance", AUC = "Area under curve",
              Attack.sensitivity = "Attack sensitivity", Error.sensitivity = "Error sensitivity")
  figure <- ggplot2::ggplot(posterior_distributions,
                            ggplot2::aes(x = Metric, y = Slope, fill = Group)) +
    ggdist::stat_halfeye(adjust = .6, width = .72, .width = 0,
                         justification = -.22, point_colour = NA, alpha = .35, color = NA)
  for (level in c(95, 80, 50)) {
    interval_data <- summary_table
    interval_data$lower <- interval_data[[paste0("CI", level, "_low")]]
    interval_data$upper <- interval_data[[paste0("CI", level, "_high")]]
    figure <- figure + ggplot2::geom_linerange(
      data = interval_data,
      ggplot2::aes(x = Metric, ymin = lower, ymax = upper, color = Group),
      linewidth = c("95" = .9, "80" = 1.6, "50" = 2.6)[as.character(level)],
      alpha = c("95" = .35, "80" = .65, "50" = 1)[as.character(level)],
      inherit.aes = FALSE
    )
  }
  figure <- figure +
    ggplot2::geom_point(data = summary_table, ggplot2::aes(Metric, Estimate),
                        size = 4.7, color = "white", inherit.aes = FALSE) +
    ggplot2::geom_point(data = summary_table, ggplot2::aes(Metric, Estimate, color = Group),
                        size = 3.4, inherit.aes = FALSE) +
    ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = .7) +
    ggplot2::coord_flip() + ggplot2::scale_fill_manual(values = group_fills, drop = FALSE) +
    ggplot2::scale_color_manual(values = group_colors, drop = FALSE) +
    ggplot2::scale_x_discrete(labels = labels) +
    ggplot2::labs(x = NULL, y = "Standardized habitat-cover coefficient") +
    ggplot2::theme_classic(base_size = 15) +
    ggplot2::theme(axis.text = ggplot2::element_text(size = 12, color = "black"),
                   axis.title.x = ggplot2::element_text(size = 15, color = "black"),
                   axis.line = ggplot2::element_line(linewidth = .8),
                   axis.ticks = ggplot2::element_line(linewidth = .8),
                   legend.position = "top", legend.title = ggplot2::element_blank(),
                   legend.text = ggplot2::element_text(size = 12))
  for (folder in c("results", "figures")) {
    dir.create(file.path(output_dir, folder), recursive = TRUE, showWarnings = FALSE)
  }
  utils::write.csv(posterior_distributions,
                   file.path(output_dir, "results", "cover_posterior_distributions.csv"), row.names = FALSE)
  utils::write.csv(summary_table,
                   file.path(output_dir, "results", "cover_effect_summary.csv"), row.names = FALSE)
  utils::write.csv(diagnostics_table,
                   file.path(output_dir, "results", "cover_model_diagnostics.csv"), row.names = FALSE)
  utils::write.csv(do.call(rbind, parameter_diagnostics),
                   file.path(output_dir, "results", "cover_parameter_diagnostics.csv"), row.names = FALSE)
  ggplot2::ggsave(file.path(output_dir, "figures", "Supplementary_Figure_5_cover_effects.pdf"),
                  figure, width = 9, height = 9, units = "in", useDingbats = FALSE)
  ggplot2::ggsave(file.path(output_dir, "figures", "Supplementary_Figure_5_cover_effects.png"),
                  figure, width = 9, height = 9, units = "in", dpi = 600)
  writeLines(capture.output(utils::sessionInfo()), file.path(output_dir, "results", "sessionInfo.txt"))
  if (length(source_hashes)) {
    stopifnot(identical(source_hashes, tools::md5sum(names(source_hashes))))
  }
  invisible(list(summary = summary_table, diagnostics = diagnostics_table,
                  posterior_distributions = posterior_distributions, figure = figure,
                  models = models))
}
