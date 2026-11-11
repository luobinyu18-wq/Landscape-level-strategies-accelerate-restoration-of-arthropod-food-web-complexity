suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))
args <- commandArgs(trailingOnly=TRUE)
comparison_only <- '--comparison-only' %in% args
args <- args[args!='--comparison-only']
stopifnot(length(args)==1L)
root <- normalizePath(args[1],mustWork=TRUE)
su <- read.csv(file.path(root,'results/recovery_summary.csv'))
plots <- read.csv(file.path(root,'inputs/elevation_model_plots.csv'))
labs <- c(B='Pollination',C='Herbivory control',D='Canopy energy flux',E='Canopy interactions',
  F='Ground-active energy flux',G='Ground-active interactions',H='Decomposition',I='Fungal channel',
  J='Bacterial channel',K='SCC size',M='Error sensitivity',N='Attack sensitivity',
  O='Directed connectance',P='Modularity',Q='Nestedness',R='AUC')
codes <- c('K','O','P','Q','E','G','D','F','B','C','H','I','J','R','M','N')
stopifnot(setequal(codes,unique(su$attribute)),nrow(su)==64L,
  all(is.finite(as.matrix(su[,c('T90_lower','T90_median','T90_upper','lambda_lower','lambda_median','lambda_upper')]))))
su$model_label <- factor(su$model,levels=c('primary','elevation_adjusted'),
  labels=c('Primary model','With elevation'))
su$landscape_label <- factor(su$landscape,levels=c('high','low'),
  labels=c('High semi-natural cover','Low semi-natural cover'))
su$position <- length(codes)+1-match(su$attribute,codes)
su$position <- su$position + ifelse(su$model=='primary',.13,-.13)
base_theme <- theme_classic(base_size=12.2,base_family='Helvetica') +
  theme(axis.text=element_text(colour='black'),axis.text.y=element_text(size=11.2),
    axis.title=element_text(size=12.8),axis.line=element_line(linewidth=.35),
    axis.ticks=element_line(linewidth=.3),strip.background=element_rect(fill='grey95',colour=NA),
    strip.text=element_text(size=12.2,face='bold',margin=margin(6,4,6,4)),
    panel.spacing.x=grid::unit(1.0,'lines'),legend.position='bottom',
    legend.title=element_blank(),legend.text=element_text(size=12.2),
    plot.margin=margin(8,8,7,7))
make_panel <- function(prefix,title,log_axis=FALSE) {
  z <- su
  z$mid <- z[[paste0(prefix,'_median')]]
  z$lower <- z[[paste0(prefix,'_lower')]]
  z$upper <- z[[paste0(prefix,'_upper')]]
  p <- ggplot(z,aes(y=position,colour=model_label,shape=model_label))+
    geom_segment(aes(x=lower,xend=upper,yend=position),linewidth=.5)+
    geom_point(aes(x=mid),size=1.9,stroke=.5)+
    facet_wrap(~landscape_label,nrow=1,scales='free_x')+
    scale_y_continuous(breaks=1:16,labels=unname(labs[rev(codes)]),limits=c(.4,16.6),expand=c(0,0))+
    scale_colour_manual(values=c('Primary model'='black','With elevation'='grey55'))+
    scale_shape_manual(values=c('Primary model'=16,'With elevation'=17))+
    labs(x=title,y=NULL)+base_theme
  if(log_axis) p <- p+scale_x_log10(labels=scales::label_number(accuracy=.001),expand=expansion(mult=c(.04,.08)))
  else p <- p+scale_x_continuous(limits=c(0,NA),breaks=scales::breaks_pretty(5),expand=expansion(mult=c(0,.04)))
  p
}
top <- make_panel('T90','Projected time to 90% recovery (years)')
bottom <- make_panel('lambda','Recovery rate (per year, logarithmic scale)',TRUE)
combined <- (top / bottom)+plot_layout(guides='collect') & theme(legend.position='bottom')
ggsave(file.path(root,'figures/Elevation_sensitivity_comparison.pdf'),combined,width=10.3,height=11.5,units='in',device=pdf,useDingbats=FALSE)
ggsave(file.path(root,'figures/Elevation_sensitivity_comparison.png'),combined,width=10.3,height=11.5,units='in',dpi=300,bg='white')
if(comparison_only) quit(save='no')
caption <- paste('Elevation sensitivity of projected recovery times and recovery rates.',
  'Upper panels show time to 90% of the draw-specific intact reference; lower panels show recovery rates.',
  'Left and right columns show high and low semi-natural habitat cover, respectively.',
  'Black circles represent the primary model and grey triangles the elevation-adjusted model.',
  'Points and horizontal intervals are posterior medians and 95% credible intervals.',
  'Both models use the same 50 restored plots, county random effects and uncertain intact reference means.',
  'The sensitivity model adds an attribute-specific linear effect of standardized elevation on log recovery rate, shared across landscape groups.',
  sprintf('Predictions are conditional on a county effect of zero and, in the adjusted model, mean elevation (%.1f m).',mean(plots$elevation_m)),
  'Horizontal scales vary among panels. Recovery-time projections beyond the observed ages depend on the assumed recovery function.')
writeLines(caption,file.path(root,'figures/Elevation_sensitivity_comparison_caption.txt'))


plots$cover_group <- factor(plots$landscape,levels=c('high','low'),labels=c('High cover','Low cover'))
distrib <- rbind(data.frame(plots,predictor='Restoration age (years)',x=plots$age),
  data.frame(plots,predictor='Semi-natural cover (%)',x=plots$cover_percent))
dp <- ggplot(distrib,aes(x=x,y=elevation_m,shape=cover_group,colour=cover_group))+
  geom_point(size=2,alpha=.85)+facet_wrap(~predictor,scales='free_x',nrow=1)+
  scale_colour_manual(values=c('High cover'='black','Low cover'='grey60'))+
  scale_shape_manual(values=c('High cover'=17,'Low cover'=16))+
  labs(x=NULL,y='Elevation (m)')+base_theme
ggsave(file.path(root,'figures/Elevation_covariate_distribution.png'),dp,width=8.4,height=4.0,dpi=300,bg='white')
write.csv(distrib[,c('plot_id','landscape','county','age','cover_percent','elevation_m','predictor','x')],
  file.path(root,'figures/Elevation_covariate_distribution_data.csv'),row.names=FALSE)
message('Elevation comparison figure and descriptive covariate plot exported.')
