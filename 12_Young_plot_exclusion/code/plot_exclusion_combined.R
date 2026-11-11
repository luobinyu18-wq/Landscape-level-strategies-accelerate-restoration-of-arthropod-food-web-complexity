#!/usr/bin/env Rscript


suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})
stopifnot(requireNamespace("ragg", quietly = TRUE))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply exactly one module-root argument.")
root <- normalizePath(args[[1L]], mustWork = TRUE)
su <- read.csv(file.path(root, "results", "recovery_summary.csv"),
               stringsAsFactors = FALSE, check.names = FALSE)
out <- file.path(root, "figures")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
models <- c("full_data", "exclude_years_1_to_5")
stopifnot(nrow(su) == 64L, setequal(unique(su$model), models),
          setequal(unique(su$landscape), c("high", "low")),
          !anyDuplicated(su[c("model", "landscape", "attribute")]))
base <- su[su$model == "full_data" & su$landscape == "high", ]
codes <- base$attribute
labels <- base$label
stopifnot(length(codes) == 16L, !anyDuplicated(codes),
          !any(grepl("belowground|soil energy|soil interactions", labels,
                     ignore.case = TRUE)))
for (m in models) for (g in c("high", "low")) {
  z <- su[su$model == m & su$landscape == g, ]
  stopifnot(nrow(z) == 16L, setequal(z$attribute, codes),
            identical(z$label[match(codes, z$attribute)], labels))
}
columns <- c("T90_lower", "T90_median", "T90_upper",
             "lambda_lower", "lambda_median", "lambda_upper")
stopifnot(all(is.finite(as.matrix(su[columns]))),
          all(su$T90_lower >= 0), all(su$lambda_lower > 0),
          all(su$T90_lower <= su$T90_median),
          all(su$T90_median <= su$T90_upper),
          all(su$lambda_lower <= su$lambda_median),
          all(su$lambda_median <= su$lambda_upper))
su$model <- factor(su$model, levels = models)
su$panel <- factor(su$landscape, levels = c("high", "low"),
                   labels = c("High cover", "Low cover"))
su$display_y <- 17L - match(su$attribute, codes) +
  ifelse(su$model == "full_data", 0.15, -0.15)
colours <- c(full_data = "#171717", exclude_years_1_to_5 = "#858585")
shapes <- c(full_data = 16, exclude_years_1_to_5 = 17)
legend_labels <- c(full_data = "Full data (50 plots)",
                   exclude_years_1_to_5 = "Excluding years 1–5 (32 plots)")
base_style <- theme_classic(base_family = "Arial", base_size = 8.2) +
  theme(
    panel.grid.major.x = element_line(colour = "#E8E8E8", linewidth = 0.2),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.border = element_rect(fill = NA, colour = "#737373", linewidth = 0.3),
    panel.spacing.x = grid::unit(0.21, "in"),
    axis.line = element_blank(),
    axis.text = element_text(colour = "#222222"),
    axis.text.x = element_text(size = 7.5),
    axis.text.y = element_text(size = 8, margin = margin(r = 4)),
    axis.title.x = element_text(size = 8.5, margin = margin(t = 4)),
    axis.ticks.y = element_blank(),
    axis.ticks = element_line(colour = "#737373", linewidth = 0.25),
    axis.ticks.length = grid::unit(2, "pt"),
    strip.background = element_rect(fill = "#F3F3F3", colour = "#737373",
                                     linewidth = 0.3),
    strip.text = element_text(size = 8.3, face = "bold", margin = margin(4, 2, 4, 2)),
    plot.title = element_text(size = 9, face = "bold", margin = margin(b = 4)),
    plot.title.position = "plot",
    legend.title = element_blank(),
    legend.text = element_text(size = 8.2),
    legend.key.width = grid::unit(16, "pt"),
    legend.key.height = grid::unit(12, "pt"),
    legend.spacing.x = grid::unit(7, "pt"),
    legend.margin = margin(1, 1, 1, 1),
    plot.margin = margin(4, 5, 3, 3)
  )

make_row <- function(metric, title, xlab, formatter) {
  d <- su
  d$lower <- d[[paste0(metric, "_lower")]]
  d$median <- d[[paste0(metric, "_median")]]
  d$upper <- d[[paste0(metric, "_upper")]]
  anchors <- data.frame(panel = factor(c("High cover", "Low cover"),
                                       levels = levels(d$panel)),
                        x = 0, y = 1)
  ggplot(d, aes(x = median, y = display_y, colour = model, shape = model)) +
    geom_hline(yintercept = 1:16, colour = "#F0F0F0", linewidth = 0.2) +
    geom_errorbar(aes(xmin = lower, xmax = upper), orientation = "y",
                   width = 0.14, linewidth = 0.34) +
    geom_point(size = 1.25, stroke = 0.2) +
    geom_blank(data = anchors, aes(x = x, y = y), inherit.aes = FALSE) +
    facet_wrap(~panel, nrow = 1, scales = "free_x") +
    scale_colour_manual(values = colours, breaks = models, labels = legend_labels) +
    scale_shape_manual(values = shapes, breaks = models, labels = legend_labels) +
    scale_y_continuous(breaks = 16:1, labels = labels,
                        expand = expansion(add = 0.42)) +
    scale_x_continuous(breaks = scales::breaks_pretty(n = 3),
                        labels = formatter, expand = expansion(mult = c(0.025, 0.06))) +
    guides(colour = guide_legend(nrow = 1), shape = guide_legend(nrow = 1)) +
    labs(x = xlab, y = NULL, title = title) + base_style
}
time_plot <- make_row("T90", "Recovery time", "Projected time to 90% recovery (years)",
                      scales::label_number(accuracy = 1, big.mark = ","))
rate_plot <- make_row("lambda", "Recovery rate",
                      expression(lambda * " (year"^{-1} * ")"),
                      scales::label_number(accuracy = 0.01))
combined <- (time_plot / rate_plot) + plot_layout(guides = "collect", heights = c(1, 1)) &
  theme(legend.position = "bottom")


checks <- lapply(list(T90 = time_plot, lambda = rate_plot), function(p) {
  b <- ggplot_build(p)
  intervals <- b$data[[2L]]
  points <- b$data[[3L]]
  stopifnot(nrow(intervals) == 64L, nrow(points) == 64L,
            all(is.finite(intervals$xmin)), all(is.finite(intervals$xmax)))
  inside <- vapply(seq_along(b$layout$panel_params), function(i) {
    z <- intervals[as.integer(intervals$PANEL) == i, ]
    lim <- b$layout$panel_params[[i]]$x.range
    all(z$xmin >= lim[1] & z$xmax <= lim[2])
  }, logical(1))
  stopifnot(all(inside))
  data.frame(points = nrow(points), intervals = nrow(intervals),
              all_intervals_visible = all(inside),
              minimum_lower = min(intervals$xmin), maximum_upper = max(intervals$xmax))
})
checks <- do.call(rbind, checks)
checks$metric <- rownames(checks)
rownames(checks) <- NULL
stopifnot(sum(checks$points) == 128L, sum(checks$intervals) == 128L)

grDevices::pdfFonts(Arial=grDevices::pdfFonts("Helvetica")[[1L]])
vector_device <- function(filename,width,height,bg='white',...) grDevices::pdf(file=filename,width=width,height=height,bg=bg,useDingbats=FALSE,...)
stem <- file.path(out, "Supplementary_Figure_24_young_plot_exclusion")
ggsave(paste0(stem, ".png"), combined, width = 6.25, height = 7.2,
         units = "in", dpi = 600, device = ragg::agg_png, bg = "white")
ggsave(paste0(stem, ".pdf"), combined, width = 6.25, height = 7.2,
         units = "in", device = vector_device, bg = "white")
ggsave(paste0(stem, "_preview.png"), combined, width = 6.25, height = 7.2,
         units = "in", dpi = 180, device = ragg::agg_png, bg = "white")
checks$width_inches <- 6.25
checks$height_inches <- 7.2
checks$png_dpi <- 600L
checks$axis_transformation <- "linear"
checks$numeric_axis_limits_set <- FALSE
print(checks)
