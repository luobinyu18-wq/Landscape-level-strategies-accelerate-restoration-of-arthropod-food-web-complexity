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
variants <- c('positive42_cover','positive42_composition','positive41_cover','positive41_composition')
effects <- list();diagnostics <- list();ppc <- list();residuals <- list();cors <- list();contrasts <- list()
share_sd <- setNames(s$scaling$divisor[match(c('shrub_share','river_share'),s$scaling$variable)],c('shrub','river'))
for(v in variants) {
  rr <- readRDS(file.path(root,'fits',paste0(v,'.rds')));stopifnot(rr$diagnostics$summary$pass)
  d <- rr$data;dr <- as.matrix(rr$fit)
  sample <- if(grepl('positive42',v))'positive42' else 'positive41'
  model <- if(d$use_composition)'Cover + composition' else 'Cover only'
  diagnostics[[v]] <- data.frame(variant=v,rr$diagnostics$summary)
  terms <- c('cover','elevation',if(d$use_composition)c('shrub','river'))
  for(j in seq_along(codes)) {
    for(term in terms) {
      b <- dr[,paste0('beta_',term,'[',j,']')]
      unit <- if(term=='cover')'10 percentage points of total cover' else if(term=='elevation')'1 SD of elevation' else '1 SD of within-habitat share'
      mult <- if(term %in% c('shrub','river')).1/share_sd[term] else 1
      qq <- q(b);rrat <- q(exp(b));disp <- q(b*mult);drat <- q(exp(b*mult))
      effects[[length(effects)+1]] <- data.frame(variant=v,sample=sample,model=model,attribute=codes[j],label=labs[j],
        term=term,n_plots=d$N/d$J,model_unit=unit,beta_lower=qq[1],beta_median=qq[2],beta_upper=qq[3],
        rate_ratio_lower=rrat[1],rate_ratio_median=rrat[2],rate_ratio_upper=rrat[3],probability_positive=mean(b>0),
        display_multiplier=unname(mult),display_beta_lower=disp[1],display_beta_median=disp[2],display_beta_upper=disp[3],
        display_rate_ratio_lower=drat[1],display_rate_ratio_median=drat[2],display_rate_ratio_upper=drat[3],
        display_unit=if(term=='elevation')'1 SD elevation' else if(term=='cover')'10 percentage points total cover' else '10 percentage points replacing intact grassland')
    }
    if(d$use_composition) {
      bc <- dr[,paste0('beta_cover[',j,']')];bs <- dr[,paste0('beta_shrub[',j,']')];br <- dr[,paste0('beta_river[',j,']')]
      cors[[length(cors)+1]] <- data.frame(variant=v,attribute=codes[j],cover_shrub=cor(bc,bs),cover_river=cor(bc,br),shrub_river=cor(bs,br))
      bb <- list(shrub_replaces_intact=.1*bs/share_sd['shrub'],river_replaces_intact=.1*br/share_sd['river'],
        river_replaces_shrub=.1*(br/share_sd['river']-bs/share_sd['shrub']))
      for(nm in names(bb)) {
        z <- q(bb[[nm]]);rz <- q(exp(bb[[nm]]))
        contrasts[[length(contrasts)+1]] <- data.frame(variant=v,attribute=codes[j],label=labs[j],contrast=nm,
          log_ratio_lower=z[1],log_ratio_median=z[2],log_ratio_upper=z[3],
          rate_ratio_lower=rz[1],rate_ratio_median=rz[2],rate_ratio_upper=rz[3],probability_positive=mean(bb[[nm]]>0))
      }
    }
    ii <- which(d$attribute==j);sel <- unique(round(seq(1,nrow(dr),length.out=4000)))
    dd <- dr[sel,,drop=FALSE];n <- length(ii);ns <- nrow(dd)
    eta <- outer(dd[,paste0('alpha[',j,']')],rep(1,n))+outer(dd[,paste0('beta_cover[',j,']')],d$cover10[ii])+
      outer(dd[,paste0('beta_elevation[',j,']')],d$elevation_z[ii])+dd[,paste0('county_u[',d$county[ii],']'),drop=FALSE]
    if(d$use_composition) eta <- eta+outer(dd[,paste0('beta_shrub[',j,']')],d$shrub_share_z[ii])+
      outer(dd[,paste0('beta_river[',j,']')],d$river_share_z[ii])
    mu <- d$c[j]+(dd[,paste0('U[',d$landscape[ii],',',j,']'),drop=FALSE]-d$c[j])*(-expm1(-sweep(exp(eta),2,d$age[ii],'*')))
    sdmat <- dd[,paste0('sigma_y[',d$landscape[ii],',',j,']'),drop=FALSE]
    set.seed(2026092900+100*match(v,variants)+j)
    yrep <- mu+matrix(rnorm(ns*n),ns,n)*sdmat
    lo <- apply(yrep,2,quantile,.025);hi <- apply(yrep,2,quantile,.975);pred <- colMeans(mu);e <- d$y[ii]-pred
    ppc[[length(ppc)+1]] <- data.frame(variant=v,attribute=codes[j],label=labs[j],coverage95=mean(d$y[ii]>=lo&d$y[ii]<=hi),
      RMSE=sqrt(mean(e^2)),residual_age_correlation=cor(e,d$age[ii]),residual_cover_correlation=cor(e,d$cover10[ii]),
      residual_shrub_correlation=cor(e,d$shrub_share_z[ii]),residual_river_correlation=cor(e,d$river_share_z[ii]),
      ppc_mean_p=mean(rowMeans(yrep)>=mean(d$y[ii])),ppc_sd_p=mean(apply(yrep,1,sd)>=sd(d$y[ii])))
    residuals[[length(residuals)+1]] <- data.frame(variant=v,attribute=codes[j],plot_id=rr$plot_id[ii],age=d$age[ii],
      observed=d$y[ii],predicted=pred,residual=e,standardized_residual=e/apply(sdmat,2,median),predictive_lower=lo,predictive_upper=hi)
  }
}
ef <- do.call(rbind,effects);dg <- do.call(rbind,diagnostics);pp <- do.call(rbind,ppc);rs <- do.call(rbind,residuals)
write.csv(ef,file.path(root,'results/effect_estimates.csv'),row.names=FALSE)
write.csv(dg,file.path(root,'results/sampling_diagnostics.csv'),row.names=FALSE)
write.csv(pp,file.path(root,'results/posterior_predictive_checks.csv'),row.names=FALSE)
write.csv(rs,file.path(root,'results/conditional_residuals.csv'),row.names=FALSE)
write.csv(do.call(rbind,cors),file.path(root,'results/coefficient_posterior_correlations.csv'),row.names=FALSE)
write.csv(do.call(rbind,contrasts),file.path(root,'results/composition_substitution_contrasts.csv'),row.names=FALSE)
comp <- list()
for(sample in c('positive42','positive41')) {
  a <- ef[ef$sample==sample&ef$term=='cover'&ef$model=='Cover only',]
  b <- ef[ef$sample==sample&ef$term=='cover'&ef$model=='Cover + composition',];b <- b[match(a$attribute,b$attribute),]
  comp[[sample]] <- data.frame(sample=sample,attribute=a$attribute,label=a$label,baseline_beta=a$beta_median,adjusted_beta=b$beta_median,
    beta_median_change=b$beta_median-a$beta_median,baseline_multiplier=a$rate_ratio_median,adjusted_multiplier=b$rate_ratio_median,
    baseline_lower=a$rate_ratio_lower,baseline_upper=a$rate_ratio_upper,adjusted_lower=b$rate_ratio_lower,adjusted_upper=b$rate_ratio_upper,
    adjusted_probability_positive=b$probability_positive)
}
write.csv(do.call(rbind,comp),file.path(root,'results/cover_effect_comparison.csv'),row.names=FALSE)
readable <- ef
readable$rate_multiplier_CrI <- sprintf('%.2f (%.2f–%.2f)',ef$display_rate_ratio_median,ef$display_rate_ratio_lower,ef$display_rate_ratio_upper)
write.csv(readable[,c('sample','model','attribute','label','term','n_plots','display_unit','rate_multiplier_CrI','probability_positive')],
  file.path(root,'results/effects_readable.csv'),row.names=FALSE)
}

theme_base <- theme_classic(base_size=12.2,base_family='Helvetica')+
  theme(axis.text=element_text(colour='black'),axis.text.y=element_text(size=11.6),axis.line=element_line(linewidth=.35),
    axis.ticks=element_line(linewidth=.3),strip.background=element_rect(fill='grey94',colour=NA),
    strip.text=element_text(face='bold',size=12.2,margin=margin(7,4,7,4)),panel.spacing=grid::unit(.9,'lines'),
    legend.position='bottom',legend.title=element_blank(),plot.margin=margin(8,9,8,8))
for(sample in if(plot_only)'positive42' else c('positive42','positive41')) {
  z <- ef[ef$sample==sample&ef$term %in% c('cover','shrub','river'),]
  z$panel <- factor(z$term,levels=c('cover','shrub','river'),labels=c('Semi-natural cover','Shrubland replaces\nintact grassland','River/riparian habitat replaces\nintact grassland'))
  z$model <- factor(z$model,levels=c('Cover only','Cover + composition'))
  z$pos <- 17-match(z$attribute,order_codes)+ifelse(z$model=='Cover only',.13,-.13)
  z$pos[z$term!='cover'] <- 17-match(z$attribute[z$term!='cover'],order_codes)
  p <- ggplot(z,aes(y=pos,colour=model,shape=model))+
    geom_vline(xintercept=0,colour='grey65',linetype='dashed',linewidth=.35)+
    geom_segment(aes(x=display_beta_lower,xend=display_beta_upper,yend=pos),linewidth=.55)+
    geom_point(aes(x=display_beta_median),size=2,stroke=.5)+facet_wrap(~panel,nrow=1,scales='free_x')+
    scale_y_continuous(breaks=1:16,labels=unname(labs[rev(order_codes)]),limits=c(.4,16.6),expand=c(0,0))+
    scale_colour_manual(values=c('black','grey50'))+scale_shape_manual(values=c(16,17))+
    labs(x='Change in log recovery rate per 10 percentage points',y=NULL)+theme_base
  name <- if(sample=='positive42')'Landscape_cover_composition_effects' else 'Landscape_cover_composition_influence_check'
  ggsave(file.path(root,'figures',paste0(name,'.png')),p,width=12.2,height=8.3,dpi=300,bg='white')
  ggsave(file.path(root,'figures',paste0(name,'.pdf')),p,width=12.2,height=8.3,device=pdf,useDingbats=FALSE)
}
if(plot_only) quit(save='no')
zz <- rbind(data.frame(plot_id=s$plots$plot_id,cover=s$plots$cover_percent,share=s$plots$shrub_share,type='Shrubland'),
  data.frame(plot_id=s$plots$plot_id,cover=s$plots$cover_percent,share=s$plots$river_share,type='River/riparian habitat'))
zz$pure_river <- zz$plot_id=='AG-41'
sp <- ggplot(zz,aes(cover,share*100,shape=pure_river))+geom_point(size=2,colour='grey30')+
  facet_wrap(~type,nrow=1)+scale_shape_manual(values=c(16,17),labels=c('Other plots','AG-41'))+
  labs(x='Semi-natural habitat cover (%)',y='Share of semi-natural habitat (%)')+theme_base
ggsave(file.path(root,'figures/Composition_data_support.png'),sp,width=8.5,height=4.5,dpi=300,bg='white')
rp <- ggplot(rs[rs$variant=='positive42_composition',],aes(predicted,standardized_residual))+
  geom_hline(yintercept=0,linetype='dashed',colour='grey60',linewidth=.3)+geom_point(size=.85,colour='grey35',alpha=.65)+
  facet_wrap(~attribute,scales='free_x',ncol=4)+labs(x='Posterior mean fitted response',y='Standardized residual')+
  theme_base+theme(legend.position='none')
ggsave(file.path(root,'figures/Residual_diagnostics.png'),rp,width=9.4,height=8,dpi=200,bg='white')
writeLines(paste('Semi-natural habitat amount and habitat-type composition as predictors of recovery rate.',
  'Points and bars are posterior medians and 95% credible intervals from matched models for 42 restored plots with positive semi-natural habitat cover.',
  'The left panel compares total-cover coefficients before and after composition adjustment. The other panels show composition coefficients in the joint model.',
  'Cover effects represent a 10 percentage-point increase in total buffer cover at fixed composition.',
  'Composition effects represent replacing 10 percentage points of intact grassland within semi-natural habitat by shrubland or river/riparian habitat, holding total cover and the remaining habitat share fixed.',
  'Both models include elevation, county random effects and landscape-specific uncertain intact reference targets.',
  'An additional matched 41-plot analysis excludes the single pure river/riparian landscape AG-41 to assess influence; the main analysis retains it.',
  'These conditional associations do not measure spatial configuration or connectivity.'),file.path(root,'figures/Figure_caption.txt'))
overview <- do.call(rbind,lapply(c('positive42','positive41'),function(sample) {
  e <- ef[ef$sample==sample&ef$model=='Cover + composition',]
  do.call(rbind,lapply(c('cover','shrub','river'),function(term) {
    z <- e[e$term==term,]
    data.frame(sample=sample,term=term,positive_medians=sum(z$beta_median>0),CrI_above_zero=sum(z$beta_lower>0),
      CrI_below_zero=sum(z$beta_upper<0),CrI_includes_zero=sum(z$beta_lower<=0&z$beta_upper>=0))
  }))
}))
write.csv(overview,file.path(root,'results/overview.csv'),row.names=FALSE)
write_json(list(completed=TRUE,n_models=4,n_new_models=3,reused_baseline='20_Landscape_diversity/positive42_cover',
  main_n=42,influence_check_n=41,attributes=16,all_sampling_diagnostics_pass=all(dg$pass),
  source_hashes=s$source_hashes,connectivity_tested=FALSE,primary_model_replaced=FALSE),file.path(root,'results/result_manifest.json'),pretty=TRUE,auto_unbox=TRUE)
print(overview);print(dg);message('COMPOSITION SUMMARY AND FIGURES COMPLETE')
