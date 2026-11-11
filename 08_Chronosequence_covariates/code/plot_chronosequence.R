

plot_chronosequence <- function(root) {
  suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
  d <- read.csv(file.path(root, "inputs/analysis_plots.csv"), check.names=FALSE)
  d$county <- factor(d$county)
  cors <- read.csv(file.path(root, "results/correlations.csv"))
  county_tests <- read.csv(file.path(root, "results/county_tests.csv"))
  cs <- read.csv(file.path(root, "results/county_age_cover_summary.csv"))
  cs$county <- factor(cs$county, levels=levels(d$county))
  stopifnot(nrow(d)==50L, nlevels(d$county)==6L)
  base_theme <- theme_classic(base_size=12.5, base_family="sans") +
    theme(axis.line=element_line(linewidth=.32), axis.ticks=element_line(linewidth=.32),
      axis.text=element_text(size=11,colour="black"), axis.title=element_text(size=11.8),
      axis.title.x=element_text(margin=margin(t=7)),
      axis.title.y=element_text(margin=margin(r=7)),
      plot.title=element_text(face="bold",size=13,margin=margin(b=5)),
      plot.subtitle=element_text(size=10.8,margin=margin(b=8),hjust=0),
      plot.margin=margin(6,9,6,6))
  cor_subtitle <- function(variable) {
    z <- cors[cors$variable1=="age" & cors$variable2==variable & cors$method=="spearman",]
    stopifnot(nrow(z)==1L)
    rho <- sprintf("%.3f",z$estimate); pp <- sprintf("%.3f",z$p)
    bquote(atop(paste("Spearman rho = ",.(rho)),paste(italic(P)," = ",.(pp),"; n = 50")))
  }
  y_scale <- function() scale_y_continuous(breaks=seq(0,30,5), limits=c(0,33),
    expand=expansion(mult=c(.01,.01)))
  p1 <- ggplot(d,aes(cover_percent,age))+geom_point(size=1.65,alpha=.72)+
    labs(x="Semi-natural habitat cover (%)",y="Restoration age (years)",
      title="Habitat cover",subtitle=cor_subtitle("cover_percent"))+
    scale_x_continuous(breaks=c(0,20,40,60))+y_scale()+base_theme
  kw <- county_tests[county_tests$response=="age" & county_tests$method=="Kruskal-Wallis",]
  stopifnot(nrow(kw)==1L)
  kwp <- sprintf("%.3f",kw$p)
  p2 <- ggplot(d,aes(county,age))+
    geom_boxplot(width=.48,outlier.shape=NA,fill="grey94",linewidth=.35)+
    geom_point(position=position_jitter(width=.13,height=0,seed=20260920),size=1.45,alpha=.75)+
    geom_text(data=cs,aes(y=32,label=paste0("n=",n)),size=3.25,vjust=.5)+
    labs(x="County code",y="Restoration age (years)",title="County",
      subtitle=bquote(atop("Kruskal-Wallis",paste(italic(P)," = ",.(kwp),"; n = 50"))))+
    y_scale()+base_theme
  g <- p1+p2+plot_layout(widths=c(1,1.1)); plot_width <- 6.5
  if("elevation_m" %in% names(d)) {
    pe <- ggplot(d,aes(elevation_m,age))+geom_point(size=1.65,alpha=.72)+
      labs(x="Elevation (m)",y="Restoration age (years)",title="Elevation",
        subtitle=cor_subtitle("elevation_m"))+
      scale_x_continuous(breaks=c(3400,3800,4200))+y_scale()+base_theme
    g <- p1+pe+p2+plot_layout(widths=c(1,1,1.1)); plot_width <- 9.6
  }
  ggsave(file.path(root,"figures/Restoration_age_covariate_checks.png"),g,
    width=plot_width,height=3.6,dpi=600,bg="white")
  ggsave(file.path(root,"figures/Restoration_age_covariate_checks.pdf"),g,
    width=plot_width,height=3.6,device="pdf",useDingbats=FALSE,bg="white")
  invisible(g)
}
if(sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  stopifnot(length(args)==1L)
  plot_chronosequence(normalizePath(args[1],mustWork=TRUE))
}
