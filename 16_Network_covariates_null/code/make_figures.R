#!/usr/bin/env Rscript


suppressPackageStartupMessages(library(ggplot2))
sa <- commandArgs(FALSE)[grepl('^--file=',commandArgs(FALSE))][1]
script <- gsub('~+~',' ',sub('^--file=','',sa),fixed=TRUE)
root <- normalizePath(file.path(dirname(script),'..'))
read_result <- function(x) read.csv(file.path(root,'results',x),check.names=FALSE)
co <- read_result('robust_covariate_coefficients.csv')
nc <- read_result('null_robust_covariate_coefficients.csv')
labels <- c(consumer_nodes='Trophic-group richness',log_links='Interaction count',
  connectance='Connectance',SCC_fraction='SCC proportion',modularity='Modularity',NODF='Nestedness',
  SCC_proportion='SCC proportion',undirected_modularity='Modularity')
model_labels <- c(Baseline='Age and cover',Community='+ Richness and abundance',
  Community_connectance='+ Connectance')
base_theme <- theme_classic(base_size=10.5)+theme(
  axis.text=element_text(colour='black'),axis.line=element_line(linewidth=.35),
  axis.ticks=element_line(linewidth=.3),strip.background=element_blank(),
  strip.text=element_text(size=11),legend.position='bottom',
  legend.text=element_text(size=9),plot.subtitle=element_text(size=9,colour='#444444'),
  panel.spacing=grid::unit(1,'lines'),plot.margin=margin(10,12,6,8))
save_plot <- function(p,name,width,height) {
  for(ext in c('png','pdf')) ggsave(file.path(root,'figures',paste0(name,'.',ext)),
    p,width=width,height=height,dpi=320,bg='white')
}
coefficient_plot <- function(d,metric_levels,models,xlabel) {
  d <- d[d$term %in% c('cover_z','age_z','age_z:cover_z') & d$model %in% models,]
  stopifnot(all(d$covariance=='HC3'),all(d$county_spec=='fixed'),
    all(is.finite(d$estimate)),all(d$conf_low<=d$conf_high))
  d$response_label <- factor(labels[d$response],levels=rev(labels[metric_levels]))
  d$term <- factor(d$term,levels=c('cover_z','age_z','age_z:cover_z'),
    labels=c('Habitat cover','Restoration age','Age × cover'))
  d$model <- factor(d$model,levels=models,labels=model_labels[models])
  ggplot(d,aes(estimate,response_label,shape=model,colour=model))+
    geom_vline(xintercept=0,linetype='dashed',colour='grey65',linewidth=.35)+
    geom_errorbar(aes(xmin=conf_low,xmax=conf_high),orientation='y',width=.11,
      position=position_dodge(.60),linewidth=.45)+
    geom_point(size=2,position=position_dodge(.60))+
    facet_wrap(~term,nrow=1,scales='free_x')+
    scale_colour_manual(values=c('#171717','#969696','#515151')[seq_along(models)])+
    scale_shape_manual(values=c(16,1,17)[seq_along(models)])+
    labs(x=xlabel,y=NULL,shape=NULL,colour=NULL,
      subtitle='County fixed effects; HC3 95% confidence intervals')+base_theme
}
p1 <- coefficient_plot(co,c('consumer_nodes','log_links','connectance','SCC_fraction','modularity','NODF'),
  c('Baseline','Community','Community_connectance'),
  'Standardized coefficient')
save_plot(p1,'Covariate_adjusted_effects',11,5.4)


p2 <- coefficient_plot(subset(nc,endpoint=='deviation'),
  c('SCC_proportion','undirected_modularity','NODF'),c('Baseline','Community'),
  'Standardized coefficient for observed minus null expectation')
save_plot(p2,'Null_model_adjusted_effects',11,3.9)
p3 <- coefficient_plot(subset(nc,endpoint=='SES'),
  c('SCC_proportion','undirected_modularity','NODF'),c('Baseline','Community'),
  'Standardized coefficient for null-model SES')
save_plot(p3,'Null_SES_sensitivity',11,3.9)

ss <- read_result('null_formal_summary.csv')
cv <- read.csv(file.path(root,'inputs','plot_covariates.csv'))
metrics <- c('SCC_proportion','undirected_modularity','NODF')
pd <- merge(ss[ss$metric %in% metrics,],cv[,c('plot_id','state','landscape')],by='plot_id')
stopifnot(nrow(pd)==210L,all(table(pd$metric)==70L))
pd$group <- ifelse(pd$state=='restored',ifelse(pd$landscape=='high','High-cover restored','Low-cover restored'),
  ifelse(pd$state=='intact','Intact','Degraded'))
pd$group <- factor(pd$group,levels=c('Intact','High-cover restored','Low-cover restored','Degraded'))
pd$metric_label <- factor(labels[pd$metric],levels=labels[metrics])
p4 <- ggplot(pd,aes(null_mean,observed,shape=group,colour=group))+
  geom_abline(intercept=0,slope=1,linetype='dashed',colour='grey65',linewidth=.4)+
  geom_point(size=1.9,alpha=.9)+facet_wrap(~metric_label,scales='free',nrow=1)+
  scale_colour_manual(values=c('#111111','#555555','#888888','#AAAAAA'))+
  scale_shape_manual(values=c(16,17,1,2))+
  labs(x='Mean of constrained null networks',y='Reconstructed network',colour=NULL,shape=NULL)+base_theme
save_plot(p4,'Observed_vs_null_structure',10.4,4.0)



oj <- read_result('covariate_joint_cover_tests.csv')
or <- read_result('robust_covariate_joint_tests.csv')
nj <- read_result('null_joint_cover_tests.csv')
nr <- read_result('null_robust_covariate_joint_tests.csv')
aa <- subset(or,model %in% c('Baseline','Community','Community_connectance'))
aa$metric <- aa$response
aa$endpoint <- 'observed'
ordinary <- subset(oj,county_spec=='random')
aa$p_mixed_ordinary <- ordinary$p_value[match(paste(aa$response,aa$model),paste(ordinary$response,ordinary$model))]
bb <- nr
ordinary <- subset(nj,county_spec=='random')
bb$p_mixed_ordinary <- ordinary$p_value[match(paste(bb$metric,bb$endpoint,bb$model),
  paste(ordinary$metric,ordinary$endpoint,ordinary$model))]
fields <- c('metric','endpoint','model','n','F','df1','df2','p_HC3','p_HC3_BH',
  'p_wild_county_sign','p_wild_county_sign_BH','p_mixed_ordinary')
summary <- rbind(aa[,fields],bb[,fields])
stopifnot(!anyNA(summary$p_mixed_ordinary))
summary$test <- 'Joint cover and age-by-cover coefficients'
write.csv(summary,file.path(root,'results','Landscape_joint_test_summary.csv'),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(root,'results/diagnostics','figure_session_info.txt'))
cat('Saved final HC3 figures and landscape joint-test summary.\n')
