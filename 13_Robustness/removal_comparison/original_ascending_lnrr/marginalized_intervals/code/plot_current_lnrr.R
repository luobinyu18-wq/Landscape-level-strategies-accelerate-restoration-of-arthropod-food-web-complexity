#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Supply the removal_comparison directory.")
root <- normalizePath(args[1], mustWork = TRUE)
input <- file.path(root, "original_ascending_lnrr", "marginalized_intervals",
                   "results", "quadrature_group_effects.csv")
before <- tools::md5sum(input)
d <- read.csv(input, stringsAsFactors = FALSE)
required <- c("scenario", "group", "n", "median_lnRR", paste0("lower_", c(95,80,50)),
              paste0("upper_", c(95,80,50)))
stopifnot(all(required %in% names(d)), nrow(d) == 8L,
          !anyDuplicated(d[c("scenario", "group")]),
          all(is.finite(as.matrix(d[setdiff(required, c("scenario", "group"))]))))
stopifnot(identical(sort(unique(d$scenario)), c("fixed_extinction", "fixed_rewiring")),
          all(d$lower_95 <= d$lower_80), all(d$lower_80 <= d$lower_50),
          all(d$lower_50 <= d$median_lnRR), all(d$median_lnRR <= d$upper_50),
          all(d$upper_50 <= d$upper_80), all(d$upper_80 <= d$upper_95))
d$scenario <- factor(d$scenario, levels=c("fixed_rewiring", "fixed_extinction"),
  labels=c("Fixed rewiring probability (0.5)", "Fixed extinction threshold (0.5)"))
d$position <- match(d$group, c("LH", "HH", "ED", "NG"))
expected <- c(fixed_rewiring=66L, fixed_extinction=70L)
stopifnot(identical(as.integer(tapply(d$n, d$scenario, sum)), as.integer(expected)))
intervals <- do.call(rbind, lapply(c(95,80,50), function(level) {
  data.frame(d[c("scenario", "position")], level=factor(paste0(level,"%"),
    levels=c("95%","80%","50%")), lower=d[[paste0("lower_",level)]],
    upper=d[[paste0("upper_",level)]])
}))
p <- ggplot(d, aes(y=position)) +
  geom_vline(xintercept=0, linetype="dashed", linewidth=.4, colour="grey35") +
  geom_segment(data=intervals, aes(x=lower, xend=upper, yend=position,
    colour=level, linewidth=level), lineend="butt") +
  geom_point(aes(x=median_lnRR), size=2.8, colour="black") +
  geom_text(aes(x=median_lnRR, label=paste0("n = ", n)),
    nudge_y=.25, size=3.6, colour="black") +
  facet_grid(. ~ scenario) +
  scale_colour_manual(name="Credible interval", values=c("95%"="grey82",
    "80%"="grey62", "50%"="grey38")) +
  scale_linewidth_manual(values=c("95%"=7, "80%"=5, "50%"=3), guide="none") +
  scale_y_continuous(breaks=1:4, limits=c(.5,4.6),
    labels=c("Restored grasslands\n(low semi-natural habitat cover)",
             "Restored grasslands\n(high semi-natural habitat cover)",
             "Severely degraded grasslands", "Intact grasslands"), expand=c(0,0)) +
  scale_x_continuous(breaks=seq(-.3,0,.1), limits=c(-.32,.02)) +
  labs(x="lnRR (ranked AUC / random AUC)", y=NULL) +
  theme_classic(base_size=12, base_family="sans") +
  theme(strip.background=element_blank(), strip.text=element_text(size=12),
        axis.text=element_text(colour="black"), axis.title=element_text(face="plain"),
        legend.position="top", legend.key.width=grid::unit(.8,"cm"),
        panel.spacing=grid::unit(1,"cm"), plot.margin=margin(10,12,10,10))
out <- file.path(root, "figures")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
stem <- file.path(out, "Supplementary_Fig_12")
ggsave(paste0(stem,".pdf"), p, width=12, height=5.4)
ggsave(paste0(stem,".png"), p, width=12, height=5.4, dpi=360, bg="white")
stopifnot(identical(before, tools::md5sum(input)))
cat("Saved plots from unchanged current posterior summaries; no model was fitted.\n")
