suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(scales))


args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
root <- normalizePath(args[[1]], mustWork = TRUE)
results_dir <- file.path(root, "results")
figure_dir <- file.path(root, "figures")
dir.create(figure_dir, showWarnings = FALSE)

codes <- c("B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "M", "N", "O", "P", "Q", "R")
labels <- c("Pollination", "Herbivory control", "Canopy energy flux", "Canopy interactions",
  "Ground-active energy flux", "Ground-active interactions", "Decomposition", "Fungal channel",
  "Bacterial channel", "SCC size", "Error sensitivity", "Attack sensitivity", "Directed connectance",
  "Modularity", "Nestedness", "AUC")
scenarios <- c("minus_SD", "mean", "plus_SD")
scenario_labels <- c("Mean - 1 SD", "Mean", "Mean + 1 SD")
scenario_colours <- c("minus_SD" = "#9A9A9A", "mean" = "#000000", "plus_SD" = "#4D4D4D")
scenario_shapes <- c("minus_SD" = 1L, "mean" = 16L, "plus_SD" = 17L)
scenario_offsets <- c("minus_SD" = .23, "mean" = 0, "plus_SD" = -.23)

prepare <- function(d) {
  stopifnot(setequal(unique(d$attribute), codes), setequal(unique(d$scenario), scenarios))
  stopifnot(all(d$label == labels[match(d$attribute, codes)]))
  d$y <- length(codes) + 1 - match(d$attribute, codes) + unname(scenario_offsets[d$scenario])
  d$scenario <- factor(d$scenario, levels = scenarios)
  d
}

validate_intervals <- function(d, prefix) {
  cols <- paste0(prefix, c("_lower", "_median", "_upper"))
  stopifnot(all(cols %in% names(d)), all(is.finite(as.matrix(d[, cols]))),
    all(as.matrix(d[, cols]) > 0), all(d[[cols[[1]]]] <= d[[cols[[2]]]]),
    all(d[[cols[[2]]]] <= d[[cols[[3]]]]))
}

base_theme <- theme_classic(base_size = 12.5, base_family = "Helvetica") +
  theme(
    axis.title.y = element_blank(),
    axis.text = element_text(colour = "#202020", size = 11.8),
    axis.text.y = element_text(margin = margin(r = 8)),
    axis.title.x = element_text(size = 12.2, margin = margin(t = 10)),
    axis.line = element_line(linewidth = .3, colour = "#333333"),
    axis.ticks = element_line(linewidth = .3, colour = "#333333"),
    axis.ticks.y = element_blank(),
    panel.grid.major.y = element_line(linewidth = .22, colour = "#ECECEC"),
    strip.background = element_blank(),
    strip.text = element_text(size = 12.5, face = "bold", margin = margin(b = 10)),
    legend.position = "top", legend.justification = "center",
    legend.title = element_text(size = 11.8), legend.text = element_text(size = 11.8),
    legend.key.width = grid::unit(21, "pt"), legend.spacing.x = grid::unit(6, "pt"),
    legend.margin = margin(0, 0, 8, 0),
    panel.spacing.x = grid::unit(20, "pt"),
    plot.margin = margin(10, 14, 10, 8)
  )

y_scale <- function() scale_y_continuous(
  breaks = seq_along(codes), labels = rev(labels),
  limits = c(.5, length(codes) + .5), expand = expansion(mult = 0)
)

scenario_scales <- function() list(
  scale_colour_manual(values = scenario_colours, breaks = scenarios, labels = scenario_labels,
    name = "Raw intact target"),
  scale_shape_manual(values = scenario_shapes, breaks = scenarios, labels = scenario_labels,
    name = "Raw intact target"),
  guides(colour = guide_legend(nrow = 1, override.aes = list(size = 2.1, linewidth = .45)),
    shape = guide_legend(nrow = 1))
)

export <- function(p, name, width, height) {
  ggsave(file.path(figure_dir, paste0(name, ".png")), p, width = width, height = height,
    units = "in", dpi = 450, bg = "white")
  ggsave(file.path(figure_dir, paste0(name, ".pdf")), p, width = width, height = height,
    units = "in", device = grDevices::pdf, useDingbats = FALSE, encoding = "WinAnsi.enc")
}

recovery_path <- file.path(results_dir, "recovery_summary.csv")
if (!file.exists(recovery_path)) stop("Recovery summaries are not yet available: ", recovery_path)
recovery <- read.csv(recovery_path, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(nrow(recovery) == 96L, !anyDuplicated(recovery[, c("scenario", "landscape", "attribute")]),
  setequal(unique(recovery$landscape), c("high", "low")))
validate_intervals(recovery, "T90")
recovery <- prepare(recovery)
recovery$landscape <- factor(recovery$landscape, levels = c("high", "low"),
  labels = c("High semi-natural habitat cover", "Low semi-natural habitat cover"))

time_plot <- ggplot(recovery, aes(x = T90_median, y = y, colour = scenario, shape = scenario)) +
  geom_errorbar(aes(xmin = T90_lower, xmax = T90_upper), orientation = "y", width = .105,
    linewidth = .38) +
  geom_point(size = 1.8, stroke = .55) +
  scale_x_log10(breaks = breaks_log(n = 6), labels = label_number(accuracy = 1, big.mark = ","),
    expand = expansion(mult = c(.04, .06))) +
  y_scale() + scenario_scales() +
  facet_wrap(~landscape, nrow = 1) + base_theme +
  labs(x = "Projected time to 90% of the scenario-specific intact target (years; log scale)")
export(time_plot, "T90_AIG_sensitivity", width = 10.2, height = 8.3)

contrast_path <- file.path(results_dir, "landscape_contrasts.csv")
if (!file.exists(contrast_path)) stop("Landscape contrast summaries are not yet available: ", contrast_path)
contrasts <- read.csv(contrast_path, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot(nrow(contrasts) == 48L, !anyDuplicated(contrasts[, c("scenario", "attribute")]))
validate_intervals(contrasts, "rate_ratio")
validate_intervals(contrasts, "T90_ratio")
contrasts <- prepare(contrasts)

ratio_plot <- ggplot(contrasts, aes(x = rate_ratio_median, y = y, colour = scenario, shape = scenario)) +
  geom_vline(xintercept = 1, colour = "#777777", linewidth = .35, linetype = "dashed") +
  geom_errorbar(aes(xmin = rate_ratio_lower, xmax = rate_ratio_upper), orientation = "y", width = .105,
    linewidth = .38) +
  geom_point(size = 1.8, stroke = .55) +
  scale_x_log10(breaks = breaks_log(n = 6), labels = label_number(accuracy = .1, trim = TRUE),
    expand = expansion(mult = c(.04, .06))) +
  y_scale() + scenario_scales() + base_theme +
  labs(x = "High-to-low recovery-rate ratio (log scale)")
export(ratio_plot, "Rate_ratio_AIG_sensitivity", width = 7.8, height = 8.3)

plot_audit <- data.frame(
  figure = c("T90_AIG_sensitivity", "Rate_ratio_AIG_sensitivity"),
  n_estimates = c(nrow(recovery), nrow(contrasts)),
  minimum_lower_bound = c(min(recovery$T90_lower), min(contrasts$rate_ratio_lower)),
  maximum_upper_bound = c(max(recovery$T90_upper), max(contrasts$rate_ratio_upper)),
  x_axis = "log10; all intervals included; no x limits imposed",
  interval = "95% posterior credible interval conditional on target scenario"
)
print(plot_audit)
