


suppressPackageStartupMessages(library(ggplot2))

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grepl("^--file=", args)])
script <- gsub("~+~", " ", script, fixed = TRUE)
if (length(script) != 1) stop("Run this file with Rscript.")
root <- normalizePath(file.path(dirname(script), ".."), mustWork = TRUE)
data_dir <- file.path(root, "data")
figure_dir <- file.path(root, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

curves <- read.csv(file.path(data_dir, "conditional_rate_curves.csv"))
effects <- read.csv(file.path(data_dir, "primary_summary.csv"))
plots <- read.csv(file.path(data_dir, "plot_inputs.csv"))
codes <- c("B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "M", "N", "O", "P", "Q", "R")
labels <- c("Pollination", "Herbivory control", "Canopy energy\nflux", "Canopy\ninteractions",
            "Ground-active\nenergy flux", "Ground-active\ninteractions", "Decomposition",
            "Fungal channel", "Bacterial channel", "SCC size", "Error sensitivity",
            "Attack sensitivity", "Directed\nconnectance", "Modularity", "Nestedness", "AUC")
names(labels) <- codes
stopifnot(nrow(curves) == 16 * 201, nrow(plots) == 50,
          setequal(unique(curves$attribute), codes),
          all(curves$lower > 0), all(curves$lower <= curves$median),
          all(curves$median <= curves$upper))
curves$attribute <- factor(curves$attribute, levels = codes)
effects <- effects[match(codes, effects$attribute), ]
annotation <- data.frame(
  attribute = factor(codes, levels = codes),
  label = sprintf("%.2f (%.2f–%.2f)", effects$rate_ratio_median,
                  effects$rate_ratio_lower, effects$rate_ratio_upper)
)
rug <- merge(data.frame(attribute = factor(codes, levels = codes)),
             data.frame(cover = plots$cover_percent), by = NULL)

p <- ggplot(curves, aes(x = cover, y = median)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), fill = "#E2E2E2", colour = NA) +
  geom_line(colour = "#000000", linewidth = 0.48, lineend = "round") +
  geom_rug(data = rug, aes(x = cover), inherit.aes = FALSE, sides = "b",
           colour = "#888888", alpha = 0.5, linewidth = 0.18,
           length = grid::unit(1.5, "mm")) +
  geom_text(data = annotation, aes(x = -Inf, y = Inf, label = label),
            inherit.aes = FALSE, hjust = -0.025, vjust = 1.6,
            family = "Helvetica", size = 3.48, colour = "#333333") +
  facet_wrap(~attribute, ncol = 4, scales = "free_y", labeller = as_labeller(labels)) +
  scale_x_continuous(breaks = c(0, 20, 40, 60),
                     expand = expansion(mult = c(0.025, 0.035))) +
  scale_y_log10(breaks = 10^(-5:3),
                labels = function(x) vapply(x, function(v)
                  format(v, scientific = FALSE, trim = TRUE), character(1)),
                expand = expansion(mult = c(0.06, 0.27))) +
  labs(x = "Semi-natural habitat cover (%)",
       y = expression("Predicted recovery rate " * lambda * " (year"^{-1} * "; log scale)")) +
  theme_classic(base_size = 12, base_family = "Helvetica") +
  theme(
    panel.grid.major.y = element_line(colour = "#F0F0F0", linewidth = 0.2),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(colour = "#555555", linewidth = 0.3),
    axis.ticks = element_line(colour = "#555555", linewidth = 0.3),
    axis.ticks.length = grid::unit(1.2, "mm"),
    axis.text = element_text(size = 10.8, colour = "#222222"),
    axis.text.x = element_text(margin = margin(t = 3)),
    axis.text.y = element_text(margin = margin(r = 3)),
    axis.title.x = element_text(size = 13.2, margin = margin(t = 9)),
    axis.title.y = element_text(size = 13.2, margin = margin(r = 9)),
    strip.background = element_blank(),
    strip.text = element_text(size = 12, face = "bold", hjust = 0,
                              margin = margin(t = 3, r = 0, b = 5, l = 0),
                              lineheight = 1.05),
    panel.spacing.x = grid::unit(11, "pt"),
    panel.spacing.y = grid::unit(12, "pt"),
    plot.margin = margin(t = 6, r = 10, b = 7, l = 5)
  )

ggsave(file.path(figure_dir, "Supplementary_Fig_19.png"), p,
       width = 8.6, height = 8.0, dpi = 600, bg = "white")
ggsave(file.path(figure_dir, "Supplementary_Fig_19.pdf"), p,
       width = 8.6, height = 8.0, device = grDevices::pdf, bg = "white",
       useDingbats = FALSE, encoding = "WinAnsi.enc")
ggsave(file.path(figure_dir, "Supplementary_Fig_19.tiff"), p,
       width = 8.6, height = 8.0, dpi = 600, compression = "lzw", bg = "white")
message("Exported Supplementary Fig. 19 (black curves, light grey intervals; no prediction points or panel letters).")
