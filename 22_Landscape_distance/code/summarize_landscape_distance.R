suppressPackageStartupMessages(library(rstan))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(jsonlite))
args <- commandArgs(trailingOnly=TRUE)
plot_only <- '--plot-only' %in% args
args <- args[args!='--plot-only'];stopifnot(length(args)==1L)
root <- normalizePath(args[1]);s <- readRDS(file.path(root,'inputs/setup.rds'))
codes <- s$codes;labs <- setNames(gsub('[\u2011\u2013\u2014]','-',s$labels),codes)
order_codes <- c('K','O','P','Q','E','G','D','F','B','C','H','I','J','R','M','N')
if(plot_only) {
  ef <- read.csv(file.path(root,'results/effect_estimates.csv'))
} else {
q <- function(x)unname(quantile(x,c(.025,.5,.975)))
variants <- c('positive42_cover','positive42_distance')
effects <- list();diagnostics <- list();ppc <- list();residuals <- list();cors <- list()
for(v in variants) {
  rr <- readRDS(file.path(root,'fits',paste0(v,'.rds')));stopifnot(rr$diagnostics$summary$pass)
  d <- rr$data;dr <- as.matrix(rr$fit)
  model <- if(d$use_distance)'Cover + mean distance' else 'Cover only'
  diagnostics[[v]] <- data.frame(variant=v,rr$diagnostics$summary)
  for(j in seq_along(codes)) {
    for(term in c('cover','elevation',if(d$use_distance)'distance')) {
      b <- dr[,paste0('beta_',term,'[',j,']')];qq <- q(b);rat <- q(exp(b))
      unit <- if(term=='cover')'10 percentage points of total cover' else if(term=='distance')'100 m of mean distance' else '1 SD of elevation'
      effects[[length(effects)+1]] <- data.frame(variant=v,model=model,attribute=codes[j],label=labs[j],
        term=term,n_plots=d$N/d$J,unit=unit,beta_lower=qq[1],beta_median=qq[2],beta_upper=qq[3],
        rate_ratio_lower=rat[1],rate_ratio_median=rat[2],rate_ratio_upper=rat[3],probability_positive=mean(b>0))
    }
    if(d$use_distance) cors[[j]] <- data.frame(attribute=codes[j],label=labs[j],
      cover_distance=cor(dr[,paste0('beta_cover[',j,']')],dr[,paste0('beta_distance[',j,']')]))
    ii <- which(d$attribute==j);sel <- unique(round(seq(1,nrow(dr),length.out=4000)))
    dd <- dr[sel,,drop=FALSE];n <- length(ii);ns <- nrow(dd)
    eta <- outer(dd[,paste0('alpha[',j,']')],rep(1,n))+outer(dd[,paste0('beta_cover[',j,']')],d$cover10[ii])+
      outer(dd[,paste0('beta_elevation[',j,']')],d$elevation_z[ii])+dd[,paste0('county_u[',d$county[ii],']'),drop=FALSE]
    if(d$use_distance) eta <- eta+outer(dd[,paste0('beta_distance[',j,']')],d$distance100[ii])
    mu <- d$c[j]+(dd[,paste0('U[',d$landscape[ii],',',j,']'),drop=FALSE]-d$c[j])*(-expm1(-sweep(exp(eta),2,d$age[ii],'*')))
    sdmat <- dd[,paste0('sigma_y[',d$landscape[ii],',',j,']'),drop=FALSE]
    set.seed(2026092970+100*match(v,variants)+j)
    yrep <- mu+matrix(rnorm(ns*n),ns,n)*sdmat
    lo <- apply(yrep,2,quantile,.025);hi <- apply(yrep,2,quantile,.975)
    pred <- colMeans(mu);e <- d$y[ii]-pred
    ppc[[length(ppc)+1]] <- data.frame(variant=v,attribute=codes[j],label=labs[j],
      coverage95=mean(d$y[ii]>=lo&d$y[ii]<=hi),RMSE=sqrt(mean(e^2)),
      residual_age_correlation=cor(e,d$age[ii]),residual_cover_correlation=cor(e,d$cover10[ii]),
      residual_distance_correlation=cor(e,d$distance100[ii]),
      ppc_mean_p=mean(rowMeans(yrep)>=mean(d$y[ii])),ppc_sd_p=mean(apply(yrep,1,sd)>=sd(d$y[ii])))
    residuals[[length(residuals)+1]] <- data.frame(variant=v,attribute=codes[j],plot_id=rr$plot_id[ii],age=d$age[ii],
      mean_distance_m=s$plots$mean_distance_m[match(rr$plot_id[ii],s$plots$plot_id)],
      observed=d$y[ii],predicted=pred,residual=e,standardized_residual=e/apply(sdmat,2,median),predictive_lower=lo,predictive_upper=hi)
  }
}
ef <- do.call(rbind,effects);dg <- do.call(rbind,diagnostics);pp <- do.call(rbind,ppc);rs <- do.call(rbind,residuals)
write.csv(ef,file.path(root,'results/effect_estimates.csv'),row.names=FALSE)
write.csv(dg,file.path(root,'results/sampling_diagnostics.csv'),row.names=FALSE)
write.csv(pp,file.path(root,'results/posterior_predictive_checks.csv'),row.names=FALSE)
write.csv(rs,file.path(root,'results/conditional_residuals.csv'),row.names=FALSE)
write.csv(do.call(rbind,cors),file.path(root,'results/coefficient_posterior_correlations.csv'),row.names=FALSE)
a <- ef[ef$term=='cover'&ef$model=='Cover only',]
b <- ef[ef$term=='cover'&ef$model=='Cover + mean distance',];b <- b[match(a$attribute,b$attribute),]
comp <- data.frame(attribute=a$attribute,label=a$label,baseline_beta=a$beta_median,adjusted_beta=b$beta_median,
  beta_median_change=b$beta_median-a$beta_median,baseline_multiplier=a$rate_ratio_median,adjusted_multiplier=b$rate_ratio_median,
  baseline_lower=a$rate_ratio_lower,baseline_upper=a$rate_ratio_upper,adjusted_lower=b$rate_ratio_lower,adjusted_upper=b$rate_ratio_upper,
  adjusted_probability_positive=b$probability_positive)
write.csv(comp,file.path(root,'results/cover_effect_comparison.csv'),row.names=FALSE)
readable <- ef
readable$rate_multiplier_CrI <- sprintf('%.2f (%.2f to %.2f)',ef$rate_ratio_median,ef$rate_ratio_lower,ef$rate_ratio_upper)
write.csv(readable[,c('model','attribute','label','term','n_plots','unit','rate_multiplier_CrI','probability_positive')],
  file.path(root,'results/effects_readable.csv'),row.names=FALSE)
}

theme_base <- theme_classic(base_size=12.2,base_family='Helvetica')+
  theme(axis.text=element_text(colour='black'),axis.text.y=element_text(size=11.6),axis.line=element_line(linewidth=.35),
    axis.ticks=element_line(linewidth=.3),strip.background=element_rect(fill='grey94',colour=NA),
    strip.text=element_text(face='bold',size=12.2,margin=margin(7,4,7,4)),panel.spacing=grid::unit(1,'lines'),
    legend.position='bottom',legend.title=element_blank(),plot.margin=margin(8,10,8,8))
z <- ef[ef$term %in% c('cover','distance'),]
z$panel <- factor(z$term,levels=c('cover','distance'),labels=c('Semi-natural cover\n(per 10 percentage points)',
  'Mean distance to semi-natural habitat\n(per 100 m)'))
z$model <- factor(z$model,levels=c('Cover only','Cover + mean distance'))
z$pos <- 17-match(z$attribute,order_codes)+ifelse(z$model=='Cover only',.13,-.13)
z$pos[z$term=='distance'] <- 17-match(z$attribute[z$term=='distance'],order_codes)
p <- ggplot(z,aes(y=pos,colour=model,shape=model))+
  geom_vline(xintercept=0,colour='grey65',linetype='dashed',linewidth=.35)+
  geom_segment(aes(x=beta_lower,xend=beta_upper,yend=pos),linewidth=.55)+geom_point(aes(x=beta_median),size=2,stroke=.5)+
  facet_wrap(~panel,nrow=1,scales='free_x')+
  scale_y_continuous(breaks=1:16,labels=unname(labs[rev(order_codes)]),limits=c(.4,16.6),expand=c(0,0))+
  scale_colour_manual(values=c('black','grey50'))+scale_shape_manual(values=c(16,17))+
  labs(x='Change in log recovery rate',y=NULL)+theme_base
ggsave(file.path(root,'figures/Landscape_cover_distance_effects.png'),p,width=10.2,height=8.1,dpi=300,bg='white')
ggsave(file.path(root,'figures/Landscape_cover_distance_effects.pdf'),p,width=10.2,height=8.1,device=pdf,useDingbats=FALSE)
if(plot_only) quit(save='no')
support <- ggplot(s$plots,aes(cover_percent,mean_distance_m,shape=factor(county)))+
  geom_point(size=2,colour='grey30')+labs(x='Semi-natural habitat cover (%)',y='Mean distance to semi-natural habitat (m)',shape='County')+
  theme_base+theme(legend.title=element_text(size=10))
ggsave(file.path(root,'figures/Distance_data_support.png'),support,width=6.5,height=5.2,dpi=250,bg='white')
rr <- rs[rs$variant=='positive42_distance',]
rr$label <- factor(rr$attribute,levels=order_codes,labels=unname(labs[order_codes]))
residlong <- rbind(data.frame(rr,predictor=rr$predicted,check='Fitted value'),
  data.frame(rr,predictor=rr$mean_distance_m,check='Mean distance (m)'))
for(check in unique(residlong$check)) {
  rplot <- ggplot(residlong[residlong$check==check,],aes(predictor,standardized_residual))+
    geom_hline(yintercept=0,linetype='dashed',colour='grey60',linewidth=.3)+
    geom_point(size=.85,colour='grey35',alpha=.65)+facet_wrap(~label,scales='free_x',ncol=4)+
    labs(x=check,y='Standardized residual')+theme_base+theme(strip.text=element_text(size=7.5),legend.position='none')
  fname <- if(check=='Fitted value')'Residuals_fitted.png' else 'Residuals_distance.png'
  ggsave(file.path(root,'figures',fname),rplot,width=10,height=8,dpi=180,bg='white')
}
writeLines(paste('Semi-natural habitat cover and mean distance as predictors of recovery rate.',
  'Points and bars show posterior medians and 95% credible intervals for 16 food-web attributes.',
  'The same 42 restored plots were included in both models, after excluding eight records with Distance = 0; all excluded plots also had zero semi-natural habitat cover.',
  'Distance is the arithmetic mean distance, in metres, from a restored grassland to semi-natural habitat patches within 500 m, not nearest-patch distance or an area-weighted connectivity index.',
  'The left panel compares cover coefficients before and after adjustment for mean distance. The right panel shows the distance coefficients in the joint model.',
  'Cover coefficients represent a 10 percentage-point increase and distance coefficients a 100 m increase, holding other predictors fixed.',
  'Both models include elevation, a shared county random effect on log recovery rate, group-specific residual scales and uncertainty in landscape-specific intact-grassland target values.',
  'The distances describe spatial separation and do not measure habitat configuration or functional connectivity comprehensively.'),
  file.path(root,'figures/Figure_caption.txt'))
overview <- do.call(rbind,lapply(c('cover','distance','elevation'),function(term) {
  e <- ef[ef$model=='Cover + mean distance'&ef$term==term,]
  data.frame(term=term,positive_medians=sum(e$beta_median>0),negative_medians=sum(e$beta_median<0),
    CrI_above_zero=sum(e$beta_lower>0),CrI_below_zero=sum(e$beta_upper<0),CrI_includes_zero=sum(e$beta_lower<=0&e$beta_upper>=0))
}))
write.csv(overview,file.path(root,'results/overview.csv'),row.names=FALSE)
write_json(list(completed=TRUE,n_models=2,n_new_models=1,reused_baseline='20_Landscape_diversity/positive42_cover',
  n_plots=42,n_excluded=8,n_attributes=16,all_sampling_diagnostics_pass=all(dg$pass),
  variable_definition=s$definition,source_hashes=s$source_hashes,composite_connectivity_tested=FALSE,
  primary_model_replaced=FALSE),file.path(root,'results/result_manifest.json'),pretty=TRUE,auto_unbox=TRUE)
print(overview);print(dg);print(readable[readable$model=='Cover + mean distance'&readable$term %in% c('cover','distance'),
  c('label','term','rate_multiplier_CrI','probability_positive')]);message('MEAN DISTANCE SUMMARY COMPLETE')
