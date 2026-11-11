#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(ggplot2))
structure_only<-'--structure-only' %in% commandArgs(TRUE)
sa<-commandArgs(FALSE)[grepl('^--file=',commandArgs(FALSE))][1]
script<-gsub('~+~',' ',sub('^--file=','',sa),fixed=TRUE)
root<-normalizePath(file.path(dirname(script),'..'))
dir.create(file.path(root,'figures'),showWarnings=FALSE,recursive=TRUE)
d<-read.csv(file.path(root,'results','robustness_hc3_coefficients.csv'))
stopifnot(all(d$county_spec=='fixed'),all(d$covariance=='HC3'),all(d$n==50))
scenario_names<-c(fixed_rewiring='Fixed rewiring probability (0.5)',
  fixed_extinction='Fixed extinction threshold (0.5)')
theme_final<-theme_classic(base_size=12.8)+theme(
  axis.text=element_text(colour='black'),strip.background=element_blank(),
  strip.text=element_text(size=12.8),axis.line=element_line(linewidth=.35),
  axis.ticks=element_line(linewidth=.3),legend.position='bottom',
  legend.text=element_text(size=11),panel.spacing=grid::unit(1,'lines'),
  plot.subtitle=element_text(size=9,colour='#444444'),
  plot.margin=margin(10,12,6,8))
save_plot<-function(p,name,w,h){for(ext in c('png','pdf'))ggsave(
  file.path(root,'figures',paste0(name,'.',ext)),p,width=w,height=h,dpi=320,bg='white')}
models<-c('Baseline','Community','Community_connectance')
pd<-subset(d,analysis=='landscape' & model %in% models &
  term %in% c('cover_z','age_z','age_z:cover_z'))
stopifnot(nrow(pd)==18)
pd$model<-factor(pd$model,levels=models,
  labels=c('Age and cover','+ Richness and abundance','+ Connectance'))
pd$scenario_label<-factor(scenario_names[pd$scenario],levels=rev(scenario_names))
pd$term<-factor(pd$term,levels=c('cover_z','age_z','age_z:cover_z'),
  labels=c('Habitat cover','Restoration age','Age × cover'))
p<-ggplot(pd,aes(estimate,scenario_label,shape=model,colour=model))+
  geom_vline(xintercept=0,linetype='dashed',colour='grey65',linewidth=.35)+
  geom_errorbar(aes(xmin=conf_low,xmax=conf_high),orientation='y',width=.10,
    position=position_dodge(.62),linewidth=.45)+
  geom_point(position=position_dodge(.62),size=2)+facet_wrap(~term,nrow=1,scales='free_x')+
  scale_colour_manual(values=c('#151515','#999999','#555555'))+
  scale_shape_manual(values=c(16,1,17))+
  labs(x='Standardized coefficient for original-algorithm AUC',y=NULL,shape=NULL,colour=NULL,
    subtitle='County fixed effects; HC3 95% confidence intervals; 50 restored plots')+theme_final
if(!structure_only)save_plot(p,'Robustness_landscape_covariates',11.2,3.8)

pd<-subset(d,analysis=='architecture' & term=='structure_z')
stopifnot(nrow(pd)==18)
pd$scenario_label<-factor(scenario_names[pd$scenario],levels=scenario_names)
pd$focal_label<-factor(pd$focal,levels=c('NODF','modularity','SCC_fraction'),
  labels=c('Nestedness','Modularity','SCC size'))
pd$model<-factor(pd$model,
  levels=c('Baseline','Community_connectance','Network_abundance_connectance'),
  labels=c('Age and cover','+ Taxon richness, abundance, connectance',
    '+ Node count, abundance, connectance'))
p2<-ggplot(pd,aes(estimate,focal_label,shape=model,colour=model))+
  geom_vline(xintercept=0,linetype='dashed',colour='grey65',linewidth=.35)+
  geom_errorbar(aes(xmin=conf_low,xmax=conf_high),orientation='y',width=.1,
    position=position_dodge(.62),linewidth=.45)+
  geom_point(position=position_dodge(.62),size=2)+
  facet_wrap(~scenario_label,nrow=1,scales='free_x')+
  scale_colour_manual(values=c('#151515','#999999','#555555'))+
  scale_shape_manual(values=c(16,1,17))+
  guides(colour=guide_legend(nrow=2,byrow=TRUE),shape=guide_legend(nrow=2,byrow=TRUE))+
  labs(x='Standardized structural association with original-algorithm AUC',y=NULL,
    shape=NULL,colour=NULL)+
  theme_final
save_plot(p2,'Robustness_structure_covariates',10.6,6.0)
if(structure_only){
  cat('Saved the structural-association figure pair only.\n')
  quit(save='no')
}


a<-read.csv(file.path(root,'results','original_auc','plot_scenario_auc.csv'))
a$scenario_label<-factor(scenario_names[a$scenario],levels=scenario_names)
a$group<-factor(a$landscape_group,levels=c('ED','LH','HH','NG'),
  labels=c('Degraded (10)','Low-cover restored (28)','High-cover restored (22)','Intact (10)'))
p3<-ggplot(a,aes(random_mean,group))+
  geom_point(position=position_jitter(width=0,height=.10,seed=20260924),
    shape=16,size=1.7,colour='grey60',alpha=.85)+
  stat_summary(fun=mean,geom='point',shape=21,fill='white',colour='black',size=2.8)+
  facet_wrap(~scenario_label,nrow=1)+
  labs(x='Original-algorithm random-removal AUC',y=NULL,
    subtitle='Plot-level means across the original parameter grid; open circles show group means')+theme_final
save_plot(p3,'Original_AUC_plot_values',10,3.8)
capture.output(sessionInfo(),file=file.path(root,'results/diagnostics','figure_session_info.txt'))
cat('Saved three final figure pairs.\n')
