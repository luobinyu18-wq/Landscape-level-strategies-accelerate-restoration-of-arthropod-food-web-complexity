suppressPackageStartupMessages(library(rstan))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))
suppressPackageStartupMessages(library(jsonlite))
args<-commandArgs(trailingOnly=TRUE)
plot_only <- '--plot-only' %in% args
args <- args[args!='--plot-only'];stopifnot(length(args)==1L)
root<-normalizePath(args[1]);s<-readRDS(file.path(root,'inputs/setup.rds'))
codes<-s$codes;labs<-setNames(s$labels,codes)
order_codes<-c('K','O','P','Q','E','G','D','F','B','C','H','I','J','R','M','N')
if(plot_only) {
  ef <- read.csv(file.path(root,'results/effect_estimates.csv'))
} else {
q<-function(x)unname(quantile(x,c(.025,.5,.975)))
variants<-c('all50_cover','all50_cover_diversity','positive42_cover','positive42_cover_diversity')
effects<-list(); diagnostics<-list(); ppc<-list(); residuals<-list(); corr<-list()
for(v in variants) {
  rr<-readRDS(file.path(root,'fits',paste0(v,'.rds')))
  stopifnot(rr$diagnostics$summary$pass)
  d<-rr$data;dr<-as.matrix(rr$fit);sample<-if(grepl('positive42',v))'positive42' else 'all50'
  model<-if(d$use_diversity)'Cover + diversity' else 'Cover only'
  diagnostics[[v]]<-data.frame(variant=v,rr$diagnostics$summary)
  terms<-c('cover','elevation',if(d$use_diversity)'diversity')
  for(j in seq_along(codes)) {
    for(term in terms) {
      b<-dr[,paste0('beta_',term,'[',j,']')]
      qq<-q(b);rat<-q(exp(b))
      effects[[length(effects)+1]]<-data.frame(variant=v,sample=sample,model=model,
        attribute=codes[j],label=labs[j],term=term,n_plots=d$N/d$J,
        beta_lower=qq[1],beta_median=qq[2],beta_upper=qq[3],
        rate_ratio_lower=rat[1],rate_ratio_median=rat[2],rate_ratio_upper=rat[3],
        probability_positive=mean(b>0))
    }
    if(d$use_diversity) corr[[length(corr)+1]]<-data.frame(variant=v,attribute=codes[j],
      cover_diversity_posterior_correlation=cor(dr[,paste0('beta_cover[',j,']')],dr[,paste0('beta_diversity[',j,']')]))
    ii<-which(d$attribute==j);sel<-unique(round(seq(1,nrow(dr),length.out=4000)))
    dd<-dr[sel,,drop=FALSE];n<-length(ii);ns<-nrow(dd)
    eta<-outer(dd[,paste0('alpha[',j,']')],rep(1,n))+
      outer(dd[,paste0('beta_cover[',j,']')],d$cover10[ii])+
      d$use_diversity*outer(dd[,paste0('beta_diversity[',j,']')],d$diversity_z[ii])+
      outer(dd[,paste0('beta_elevation[',j,']')],d$elevation_z[ii])+
      dd[,paste0('county_u[',d$county[ii],']'),drop=FALSE]
    mu<-d$c[j]+(dd[,paste0('U[',d$landscape[ii],',',j,']'),drop=FALSE]-d$c[j])*(-expm1(-sweep(exp(eta),2,d$age[ii],'*')))
    sdmat<-dd[,paste0('sigma_y[',d$landscape[ii],',',j,']'),drop=FALSE]
    set.seed(2026092800+100*match(v,variants)+j)
    yrep<-mu+matrix(rnorm(ns*n),ns,n)*sdmat
    lo<-apply(yrep,2,quantile,.025);hi<-apply(yrep,2,quantile,.975);pred<-colMeans(mu)
    e<-d$y[ii]-pred
    ppc[[length(ppc)+1]]<-data.frame(variant=v,attribute=codes[j],label=labs[j],
      coverage95=mean(d$y[ii]>=lo&d$y[ii]<=hi),RMSE=sqrt(mean(e^2)),
      residual_age_correlation=cor(e,d$age[ii]),residual_cover_correlation=cor(e,d$cover10[ii]),
      residual_diversity_correlation=cor(e,d$diversity_z[ii]),
      residual_elevation_correlation=cor(e,d$elevation_z[ii]),
      ppc_mean_p=mean(rowMeans(yrep)>=mean(d$y[ii])),ppc_sd_p=mean(apply(yrep,1,sd)>=sd(d$y[ii])))
    residuals[[length(residuals)+1]]<-data.frame(variant=v,attribute=codes[j],
      plot_id=rr$plot_id[ii],age=d$age[ii],cover10=d$cover10[ii],diversity_z=d$diversity_z[ii],
      elevation_z=d$elevation_z[ii],observed=d$y[ii],predicted=pred,residual=e,
      standardized_residual=e/apply(sdmat,2,median),predictive_lower=lo,predictive_upper=hi)
  }
}
ef<-do.call(rbind,effects);dg<-do.call(rbind,diagnostics);pp<-do.call(rbind,ppc);rs<-do.call(rbind,residuals)
write.csv(ef,file.path(root,'results/effect_estimates.csv'),row.names=FALSE)
write.csv(dg,file.path(root,'results/sampling_diagnostics.csv'),row.names=FALSE)
write.csv(pp,file.path(root,'results/posterior_predictive_checks.csv'),row.names=FALSE)
write.csv(rs,file.path(root,'results/conditional_residuals.csv'),row.names=FALSE)
write.csv(do.call(rbind,corr),file.path(root,'results/coefficient_posterior_correlations.csv'),row.names=FALSE)
comp<-list()
for(sample in c('all50','positive42')) {
  a<-ef[ef$sample==sample&ef$term=='cover'&ef$model=='Cover only',]
  b<-ef[ef$sample==sample&ef$term=='cover'&ef$model=='Cover + diversity',]
  b<-b[match(a$attribute,b$attribute),]
  comp[[sample]]<-data.frame(sample=sample,attribute=a$attribute,label=a$label,
    baseline_beta=a$beta_median,adjusted_beta=b$beta_median,
    beta_median_change=b$beta_median-a$beta_median,
    baseline_multiplier=a$rate_ratio_median,adjusted_multiplier=b$rate_ratio_median,
    baseline_lower=a$rate_ratio_lower,baseline_upper=a$rate_ratio_upper,
    adjusted_lower=b$rate_ratio_lower,adjusted_upper=b$rate_ratio_upper,
    adjusted_probability_positive=b$probability_positive)
}
cmp<-do.call(rbind,comp)
write.csv(cmp,file.path(root,'results/cover_effect_comparison.csv'),row.names=FALSE)
readable<-ef
readable$rate_multiplier_CrI<-sprintf('%.2f (%.2f–%.2f)',ef$rate_ratio_median,ef$rate_ratio_lower,ef$rate_ratio_upper)
write.csv(readable[,c('sample','model','attribute','label','term','n_plots','rate_multiplier_CrI','probability_positive')],
  file.path(root,'results/effects_readable.csv'),row.names=FALSE)
}

theme_base<-theme_classic(base_size=12.2,base_family='Helvetica')+
  theme(axis.text=element_text(colour='black'),axis.text.y=element_text(size=11.6),
    axis.line=element_line(linewidth=.35),axis.ticks=element_line(linewidth=.3),
    strip.background=element_rect(fill='grey94',colour=NA),
    strip.text=element_text(face='bold',size=12.8,margin=margin(7,5,7,5)),
    panel.spacing=grid::unit(.9,'lines'),legend.position='bottom',legend.title=element_blank(),
    plot.margin=margin(8,9,8,8))
for(sample in if(plot_only)'all50' else c('all50','positive42')) {
  z<-ef[ef$sample==sample&ef$term %in% c('cover','diversity'),]
  z$panel<-factor(z$term,levels=c('cover','diversity'),
    labels=c('Cover effect per 10 percentage points','Diversity effect per 1 SD'))
  z$model<-factor(z$model,levels=c('Cover only','Cover + diversity'))
  z$pos<-17-match(z$attribute,order_codes)+ifelse(z$model=='Cover only',.13,-.13)
  z$pos[z$term=='diversity']<-17-match(z$attribute[z$term=='diversity'],order_codes)
  p<-ggplot(z,aes(y=pos,colour=model,shape=model))+
    geom_vline(xintercept=0,colour='grey65',linetype='dashed',linewidth=.35)+
    geom_segment(aes(x=beta_lower,xend=beta_upper,yend=pos),linewidth=.55)+
    geom_point(aes(x=beta_median),size=2,stroke=.5)+
    facet_wrap(~panel,nrow=1,scales='free_x')+
    scale_y_continuous(breaks=1:16,labels=unname(labs[rev(order_codes)]),limits=c(.4,16.6),expand=c(0,0))+
    scale_colour_manual(values=c('black','grey50'))+scale_shape_manual(values=c(16,17))+
    labs(x='Coefficient on log recovery rate',y=NULL)+theme_base
  name<-if(sample=='all50')'Landscape_cover_diversity_effects' else 'Landscape_cover_diversity_positive_cover_check'
  ggsave(file.path(root,'figures',paste0(name,'.png')),p,width=10.5,height=8.3,dpi=300,bg='white')
  ggsave(file.path(root,'figures',paste0(name,'.pdf')),p,width=10.5,height=8.3,device=pdf,useDingbats=FALSE)
}
if(plot_only) quit(save='no')
plotdata<-s$plots
plotdata$presence<-factor(ifelse(plotdata$SNH_present,'Positive semi-natural cover','No semi-natural habitat'))
support<-ggplot(plotdata,aes(cover_percent,diversity,shape=presence))+
  geom_point(size=2.2,alpha=.75)+scale_shape_manual(values=c(1,16))+
  labs(x='Semi-natural habitat cover (%)',y='Within-semi-natural habitat Shannon diversity')+theme_base
ggsave(file.path(root,'figures/Landscape_cover_diversity_support.png'),support,width=6.8,height=4.5,dpi=300,bg='white')
resplot<-ggplot(rs[rs$variant=='all50_cover_diversity',],aes(predicted,standardized_residual))+
  geom_hline(yintercept=0,linetype='dashed',colour='grey60',linewidth=.3)+
  geom_point(size=.85,colour='grey35',alpha=.65)+facet_wrap(~attribute,scales='free_x',ncol=4)+
  labs(x='Posterior mean fitted response',y='Standardized residual')+theme_base+theme(legend.position='none')
ggsave(file.path(root,'figures/Residual_diagnostics.png'),resplot,width=9.4,height=8.0,dpi=200,bg='white')
caption<-paste('Continuous semi-natural habitat cover and habitat-type diversity as predictors of recovery rate.',
  'Points and bars are posterior medians and 95% credible intervals.',
  'The left panel compares the cover coefficient before and after diversity adjustment;',
  'the right panel shows the diversity coefficient in the joint model.',
  'Both matched models include elevation, county random effects and landscape-specific uncertain intact reference means.',
  'Cover coefficients represent a 10 percentage-point increase, and diversity coefficients a one-SD increase',
  sprintf('(%.4f Shannon units).',s$scaling$divisor[2]),
  'The main figure uses all 50 restored plots; a separate matched analysis retains only the 42 plots with positive semi-natural cover.',
  'Diversity at the eight zero-cover plots is assigned zero as an operational convention.',
  'This index measures within-semi-natural habitat composition diversity, not spatial connectivity.')
writeLines(caption,file.path(root,'figures/Figure_caption.txt'))
overview<-do.call(rbind,lapply(c('all50','positive42'),function(sample) {
  e<-ef[ef$sample==sample&ef$model=='Cover + diversity',]
  cv<-e[e$term=='cover',];hv<-e[e$term=='diversity',]
  data.frame(sample=sample,cover_positive_medians=sum(cv$beta_median>0),
    cover_CrI_above_zero=sum(cv$beta_lower>0),cover_CrI_below_zero=sum(cv$beta_upper<0),
    diversity_positive_medians=sum(hv$beta_median>0),diversity_CrI_above_zero=sum(hv$beta_lower>0),
    diversity_CrI_below_zero=sum(hv$beta_upper<0),
    cover_multiplier_min=min(cv$rate_ratio_median),cover_multiplier_max=max(cv$rate_ratio_median))
}))
write.csv(overview,file.path(root,'results/overview.csv'),row.names=FALSE)
write_json(list(completed=TRUE,all_sampling_diagnostics_pass=all(dg$pass),
  n_models=4,main_n=50,positive_cover_n=42,n_attributes=16,
  source_hashes=s$source_hashes,stan_md5=unname(tools::md5sum(file.path(root,'code/landscape_diversity.stan'))),
  zero_cover_treatment='Operational H=0; matched positive-cover subset analysis',
  conclusions_are_associational=TRUE,configuration_or_connectivity_tested=FALSE),
  file.path(root,'results/result_manifest.json'),pretty=TRUE,auto_unbox=TRUE)
print(overview);print(dg)
message('SUMMARY AND FIGURES COMPLETE')
