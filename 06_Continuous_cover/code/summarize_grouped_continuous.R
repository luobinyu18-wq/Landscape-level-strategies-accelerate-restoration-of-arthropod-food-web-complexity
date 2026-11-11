suppressPackageStartupMessages(library(rstan))
suppressPackageStartupMessages(library(jsonlite))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
root <- normalizePath(args[1],mustWork=TRUE)
s <- readRDS(file.path(root,'inputs/setup.rds'))
for(f in c('data','results','figures'))dir.create(file.path(root,f),showWarnings=FALSE)
codes <- as.character(s$map$attribute)
variants <- c('primary','no_cover','wide_prior')
q3 <- function(x)unname(quantile(x,c(.025,.5,.975)))
effects <- diagnostic_rows <- ppcs <- residuals <- curves <- target_rows <- list()
for(v in variants) for(j in seq_along(codes)) {
  rr <- readRDS(file.path(root,'analysis',v,codes[j],'result.rds'))
  stopifnot(rr$diagnostics$summary$pass)
  d <- rr$data; dr <- as.matrix(rr$fit)
  beta <- d$use_cover*dr[,'beta_raw']
  qb <- q3(beta); qm <- q3(exp(beta)); qa <- q3(exp(dr[,'alpha']))
  di <- diff(quantile(s$plots$cover_percent,c(.25,.75)))/10
  qi <- q3(exp(beta*di))
  effects[[length(effects)+1]] <- data.frame(attribute=codes[j],label=s$map$label[j],variant=v,c=d$c,
    beta_lower=qb[1],beta_median=qb[2],beta_upper=qb[3],rate_ratio_lower=qm[1],rate_ratio_median=qm[2],rate_ratio_upper=qm[3],
    probability_positive=mean(beta>0),iqr_ratio_lower=qi[1],iqr_ratio_median=qi[2],iqr_ratio_upper=qi[3],
    rate_at_mean_lower=qa[1],rate_at_mean_median=qa[2],rate_at_mean_upper=qa[3],
    county_sd_median=median(dr[,'county_sd']),sigma_median=median(dr[,'sigma']))
  diagnostic_rows[[length(diagnostic_rows)+1]] <- data.frame(attribute=codes[j],variant=v,
    chains=rr$chains,warmup_per_chain=rr$iterations/2,retained_per_chain=rr$iterations/2,
    attempts=rr$attempts,adapt_delta=rr$control$adapt_delta,max_treedepth=rr$control$max_treedepth,
    rr$diagnostics$summary)
  for(g in 1:2) {
    U <- dr[,sprintf('U[%d]',g)];theta <- dr[,sprintf('theta[%d]',g)]
    qu <- q3(U);qt <- q3(theta*s$common_raw_mean[j])
    target_rows[[length(target_rows)+1]] <- data.frame(attribute=codes[j],variant=v,landscape=c('high','low')[g],
      U_lower=qu[1],U_median=qu[2],U_upper=qu[3],AIG_raw_lower=qt[1],AIG_raw_median=qt[2],AIG_raw_upper=qt[3])
  }
  mu <- as.matrix(rr$fit,pars='mu')
  sel <- seq_len(nrow(mu));sig <- dr[sel,'sigma']
  set.seed(2026110940L+100L*match(v,variants)+j)
  yrep <- mu+matrix(rnorm(length(mu),sd=rep(sig,ncol(mu))),nrow=nrow(mu))
  lo <- apply(yrep,2,quantile,.025);hi <- apply(yrep,2,quantile,.975)
  pred <- colMeans(mu);res <- d$y-pred
  pp <- data.frame(attribute=codes[j],variant=v,coverage95=mean(d$y>=lo&d$y<=hi),RMSE=sqrt(mean(res^2)),
    resid_age_cor=cor(res,s$plots$age),resid_cover_cor=cor(res,s$plots$cover_percent),
    ppc_mean_p=mean(rowMeans(yrep)>=mean(d$y)),ppc_sd_p=mean(apply(yrep,1,sd)>=sd(d$y)))
  ppcs[[length(ppcs)+1]] <- pp
  residuals[[length(residuals)+1]] <- data.frame(s$plots,attribute=codes[j],variant=v,
    observed=d$y,predicted=pred,residual=res,standardized_residual=res/median(sig),predictive_lower=lo,predictive_upper=hi)
  if(v=='primary') {
    xx <- seq(min(s$plots$cover_percent),max(s$plots$cover_percent),length.out=201)
    values <- exp(outer(beta,(xx-s$cover_center)/10)+dr[,'alpha'])
    qq <- t(apply(values,2,q3))
    curves[[j]] <- data.frame(attribute=codes[j],cover=xx,lower=qq[,1],median=qq[,2],upper=qq[,3])
  }
}
ef <- do.call(rbind,effects);dg <- do.call(rbind,diagnostic_rows);pp <- do.call(rbind,ppcs)
rs <- do.call(rbind,residuals);cu <- do.call(rbind,curves);targets <- do.call(rbind,target_rows)
stopifnot(nrow(ef)==48L,nrow(dg)==48L,all(dg$pass))
primary <- ef[ef$variant=='primary',];primary <- primary[match(codes,primary$attribute),]
for(out in c('data','results')) {
  write.csv(ef,file.path(root,out,'all_effects.csv'),row.names=FALSE)
  write.csv(dg,file.path(root,out,'all_diagnostics.csv'),row.names=FALSE)
  write.csv(pp,file.path(root,out,'all_predictive_checks.csv'),row.names=FALSE)
  write.csv(rs,file.path(root,out,'conditional_residuals.csv'),row.names=FALSE)
  write.csv(primary,file.path(root,out,'primary_summary.csv'),row.names=FALSE)
  write.csv(cu,file.path(root,out,'conditional_rate_curves.csv'),row.names=FALSE)
  write.csv(targets,file.path(root,out,'intact_targets.csv'),row.names=FALSE)
  write.csv(s$plots,file.path(root,out,'plot_inputs.csv'),row.names=FALSE)
}
manifest <- list(n_plots=50,n_attributes=16,n_models=48,all_sampling_diagnostics_pass=all(dg$pass),
  positive_attributes=primary$attribute[primary$beta_lower>0],
  uncertain_attributes=primary$attribute[primary$beta_lower<=0&primary$beta_upper>=0],
  supported_effect_median_range=range(primary$rate_ratio_median[primary$beta_lower>0]),
  sensitivity_positive_counts=as.list(tapply(ef$beta_lower>0,ef$variant,sum)),
  max_rhat=max(dg$max_rhat),min_ess_bulk=min(dg$min_ess_bulk),min_ess_tail=min(dg$min_ess_tail),
  divergences=sum(dg$divergences),depth_hits=sum(dg$depth_hits),min_ebfmi=min(dg$min_ebfmi),
  diagnostic_refits=dg[dg$attempts>1,c('attribute','variant','chains','warmup_per_chain','retained_per_chain','attempts')],
  target_definition='Landscape-specific uncertain intact means; common fixed initial value; continuous cover predictor of log rate')
write_json(manifest,file.path(root,'results/result_manifest.json'),pretty=TRUE,auto_unbox=TRUE)
print(manifest)
