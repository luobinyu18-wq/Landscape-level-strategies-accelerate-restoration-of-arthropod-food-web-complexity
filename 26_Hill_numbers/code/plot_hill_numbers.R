


options(warn = 1)
args_all <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args_all, value = TRUE)
script_path <- gsub("~+~", " ", sub("^--file=", "", script_arg), fixed = TRUE)
root <- dirname(dirname(normalizePath(script_path, mustWork = TRUE)))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L || any(!grepl("^--results=", args))) stop("Use --results=PATH or no argument.")
result_dir <- if (length(args)) sub("^--results=", "", args) else file.path(root, "results", "current")
for (pkg in c("ggplot2", "patchwork", "ragg")) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop("Install ", pkg, ".")
}
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))
raw <- read.csv(file.path(result_dir, "hill_observed_asymptotic.csv"), check.names = FALSE)
metadata_path <- file.path(dirname(root), "01_Primary_recovery", "sources", "plot_metadata.csv")
meta <- read.csv(metadata_path, stringsAsFactors = FALSE)
stopifnot(nrow(meta) == 50L, !anyDuplicated(meta$plot_id),
          sum(meta$landscape == "high") == 22L, sum(meta$landscape == "low") == 28L)
meta$cover_scaled <- (meta$cover_percent - min(meta$cover_percent)) / diff(range(meta$cover_percent))
meta$age_group <- ifelse(meta$age < 10, "<10 years", ">=10 years")
q_labels <- c("Species richness" = 0, "Shannon diversity" = 1, "Simpson diversity" = 2)
raw$q <- unname(q_labels[raw$Diversity])
stopifnot(nrow(raw) == 210L, !anyNA(raw$q), !anyDuplicated(paste(raw$Assemblage, raw$q)))
d <- merge(raw, meta, by.x = "Assemblage", by.y = "plot_id", all = FALSE, sort = FALSE)
stopifnot(nrow(d) == 150L, !anyNA(d), length(unique(d$Assemblage)) == 50L)
d <- d[order(match(d$Assemblage, paste0("AG-", 1:50)), d$q), ]
figure_dir <- file.path(root, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(d, file.path(result_dir, "figure3_plot_data.csv"), row.names = FALSE)

cover_colors <- c(high = "#61328B", low = "#999999")
age_colors <- c("<10 years" = "#599FCB", ">=10 years" = "#E58A19")
fits <- list()
preds <- list()
panels <- list()
theme_hill <- theme_bw(base_size = 11, base_family = "Helvetica") + theme(
  panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#EBEBEB", linewidth = .30),
  panel.border = element_rect(colour = "#505050", linewidth = .5),
  axis.text = element_text(colour = "black", size = 10.5),
  axis.title = element_text(face = "plain", size = 11),
  plot.title = element_text(size = 13, face = "bold", hjust = .5),
  plot.margin = margin(5, 5, 5, 5), legend.position = "none")

panel_index <- 0L
for (response in c("Estimator", "Observed")) {
  for (predictor in c("age", "cover_scaled")) {
    for (qval in 0:2) {
      panel_index <- panel_index + 1L
      dd <- d[d$q == qval, ]
      group_name <- if (predictor == "age") "landscape" else "age_group"
      groups <- if (predictor == "age") c("high", "low") else c("<10 years", ">=10 years")
      palette <- if (predictor == "age") cover_colors else age_colors
      dd$x <- dd[[predictor]]
      dd$y <- dd[[response]]
      dd$group <- factor(dd[[group_name]], levels = groups)
      pp <- list()
      labels <- character()
      for (group in groups) {
        sub <- dd[dd$group == group, ]
        model <- lm(y ~ x, data = sub)
        sm <- summary(model)
        ci <- confint(model)["x", ]
        stat <- data.frame(response = response, predictor = predictor, q = qval,
          group = group, n = nrow(sub), intercept = coef(model)[1], slope = coef(model)[2],
          slope_se = sm$coefficients[2, 2], slope_lower95 = ci[1], slope_upper95 = ci[2],
          t = sm$coefficients[2, 3], df = df.residual(model), P = sm$coefficients[2, 4],
          R_squared = sm$r.squared, stringsAsFactors = FALSE, row.names = NULL)
        fits[[length(fits) + 1L]] <- stat
        pvalue <- stat$P
        stars <- if (pvalue < .001) "***" else if (pvalue < .01) "**" else if (pvalue < .05) "*" else ""
        labels <- c(labels, sprintf("Slope = %.2f; R² = %.2f%s", stat$slope, stat$R_squared, stars))
        grid <- data.frame(x = seq(min(sub$x), max(sub$x), length.out = 150))
        prediction <- as.data.frame(predict(model, newdata = grid, interval = "confidence", level = .95))
        pr <- cbind(grid, prediction, group = group)
        pp[[length(pp) + 1L]] <- pr
        preds[[length(preds) + 1L]] <- cbind(response, predictor, q = qval, pr)
      }
      pr <- do.call(rbind, pp)
      
      data_range <- if (response == "Estimator") range(c(dd$LCL, dd$UCL, pr$lwr, pr$upr)) else range(c(dd$y, pr$lwr, pr$upr))
      span <- diff(data_range)
      ylimits <- c(max(0, data_range[1] - .05 * span), data_range[2] + .22 * span)
      annotation <- data.frame(x = if (predictor == "age") 0.5 else .015,
        y = data_range[2] + c(.18, .085) * span, label = labels, group = groups)
      p <- ggplot(dd, aes(x, y)) +
        geom_ribbon(data = pr, aes(x = x, ymin = lwr, ymax = upr, group = group),
                    inherit.aes = FALSE, fill = "#BDBDBD", alpha = .40) +
        geom_line(data = pr, aes(x = x, y = fit, colour = group), inherit.aes = FALSE, linewidth = .7)
      if (response == "Estimator") p <- p + geom_errorbar(aes(ymin = LCL, ymax = UCL),
        width = if (predictor == "age") .22 else .008, linewidth = .32, colour = "#555555")
      p <- p + geom_point(aes(fill = group), shape = 21, size = 2.3, stroke = .4, colour = "#303030", alpha = .85) +
        geom_text(data = annotation, aes(x = x, y = y, label = label, colour = group),
                  inherit.aes = FALSE, hjust = 0, size = 3.05, family = "Helvetica") +
        scale_colour_manual(values = palette) + scale_fill_manual(values = palette) +
        coord_cartesian(ylim = ylimits) + theme_hill +
        labs(x = if (predictor == "age") "Restoration age (years)" else "Standardized semi-natural habitat cover",
             y = if (qval == 0) if (response == "Estimator") "Asymptotic diversity" else "Observed diversity" else NULL,
             title = if (panel_index <= 3) paste0("Hill diversity D", qval) else NULL)
      if (predictor == "age") p <- p + scale_x_continuous(limits = c(0, 30), breaks = c(0, 10, 20, 30), expand = expansion(mult = c(.015, .025)))
      else p <- p + scale_x_continuous(limits = c(0, 1), breaks = c(0, .25, .5, .75, 1), labels = c("0", "0.25", "0.50", "0.75", "1.00"), expand = expansion(mult = c(.025, .025)))
      if (qval != 1) p <- p + labs(x = NULL)
      panels[[panel_index]] <- p
    }
  }
}

legend_data <- data.frame(x = c(0, 1.0, 2.05, 3.38), y = 1,
  label = c("High cover (n = 22)", "Low cover (n = 28)", "Age <10 years (n = 33)", "Age >=10 years (n = 17)"),
  colour = unname(c(cover_colors, age_colors)))
legend_only <- ggplot(legend_data, aes(x, y)) + geom_point(aes(colour = colour), size = 2.3) +
  geom_text(aes(label = label), nudge_x = .08, hjust = 0, size = 3.2, family = "Helvetica") +
  scale_colour_identity() + scale_x_continuous(limits = c(-.08, 4.8)) +
  coord_cartesian(ylim = c(.8, 1.2), clip = "off") +
  theme_void(base_family = "Helvetica") + theme(plot.margin = margin(2, 5, 2, 25))
body <- wrap_plots(panels, ncol = 3)
figure <- legend_only / body + plot_layout(heights = c(.30, 11.8))
ggsave(file.path(figure_dir, "Supplementary_Figure_3_Hill_numbers.pdf"), figure,
       width = 10, height = 13, device = grDevices::pdf, useDingbats = FALSE, bg = "white")
ggsave(file.path(figure_dir, "Supplementary_Figure_3_Hill_numbers.png"), figure,
       width = 10, height = 13, units = "in", dpi = 360, device = ragg::agg_png, bg = "white")
write.csv(do.call(rbind, fits), file.path(result_dir, "figure3_regression_results.csv"), row.names = FALSE)
write.csv(do.call(rbind, preds), file.path(result_dir, "figure3_fitted_lines.csv"), row.names = FALSE)
writeLines(c("Figure 3 uses 50 restored plots matched by plot_id to the primary model metadata.",
  "Coverage groups: existing primary-model assignments, high=22 and low=28.",
  "Age groups: <10 years (n=33), >=10 years (n=17).",
  "Cover is min-max standardized across the 50 restored plots.",
  "Separate ordinary least-squares models are fitted for each response, Hill order and displayed group.",
  "Vertical bars: iNEXT asymptotic 95% confidence intervals. Ribbons: fitted-mean 95% confidence intervals.",
  "Slope tests are two-sided; * P<0.05, ** P<0.01, *** P<0.001; P values are unadjusted.",
  paste0("metadata_md5=", unname(tools::md5sum(metadata_path)))), file.path(result_dir, "figure3_settings.txt"))
capture.output(sessionInfo(), file = file.path(result_dir, "figure3_sessionInfo.txt"))
cat("Supplementary Figure 3 and 24 regression summaries written.\n")
