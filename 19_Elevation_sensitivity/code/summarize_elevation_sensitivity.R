suppressPackageStartupMessages(library(rstan))
suppressPackageStartupMessages(library(jsonlite))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
root <- normalizePath(args[1],mustWork=TRUE)
primary <- file.path(dirname(root),'01_Primary_recovery')
s <- readRDS(file.path(root,'inputs/setup.rds'))
bs <- s$primary_setup$base_setup
models <- list(primary=readRDS(file.path(primary,'fits/distributional_AIG.rds')),
  elevation_adjusted=readRDS(file.path(root,'fits/elevation_adjusted.rds')))
stopifnot(all(vapply(models,function(x)isTRUE(x$diagnostics$summary$pass),logical(1))))
protected <- file.path(root,names(s$source_hashes))
stopifnot(identical(unname(tools::md5sum(protected)),unname(s$source_hashes)))
q3 <- function(x) {
  stopifnot(length(x)>0L,all(is.finite(x)))
  unname(quantile(x,c(.025,.5,.975)))
}
extended_q3 <- function(x) {
  x <- sort(x[!is.na(x)])
  if (!length(x)) return(rep(NA_real_,3L))
  vapply(c(.025,.5,.975),function(p) {
    h <- 1+(length(x)-1)*p; i <- floor(h); k <- ceiling(h)
    if(i==k || x[i]==x[k]) return(x[i])
    if(is.infinite(x[k])) return(Inf)
    x[i]+(h-i)*(x[k]-x[i])
  },numeric(1))
}
pack <- function(x,prefix) setNames(as.list(q3(x)),paste0(prefix,c('_lower','_median','_upper')))
safe_cor <- function(x,y) if(sd(x)>0 && sd(y)>0)cor(x,y) else NA_real_
rows <- contrasts <- ppcs <- residuals <- diagnostic_rows <- beta_rows <- dependence <- list()
for (model in names(models)) {
  x <- models[[model]]; dat <- x$data; dd <- as.matrix(x$fit)
  stopifnot(identical(dat[names(s$primary_setup$data)],s$primary_setup$data))
  diagnostic_rows[[model]] <- data.frame(model=model,x$diagnostics$summary)
  nd <- nrow(dd)
  sel <- unique(round(seq(1,nd,length.out=min(2000L,nd))))
  times <- list(matrix(NA_real_,nd,16),matrix(NA_real_,nd,16))
  rec30 <- list(matrix(NA_real_,nd,16),matrix(NA_real_,nd,16))
  for (g in 1:2) for (j in 1:16) {
    landscape <- c('high','low')[g]
    rate <- dd[,sprintf('b[%d,%d]',g,j)]
    U <- dd[,sprintf('U[%d,%d]',g,j)]
    c0 <- dat$c[g,j]
    T90 <- pmax(0,log((U-c0)/(.1*U))/rate)
    R30 <- c0+(U-c0)*(-expm1(-30*rate))
    R30_pct <- 100*R30/U
    gain30 <- 100*(R30-c0)/U
    times[[g]][,j] <- T90
    rec30[[g]][,j] <- R30_pct
    row <- c(list(model=model,landscape=landscape,attribute=bs$codes[j],label=bs$labels[j]),
      pack(rate,'lambda'),pack(T90,'T90'),pack(R30_pct,'R30_pct'),pack(gain30,'gain30_pp'),
      list(probability_T90_zero=mean(T90==0),c=c0,
        reference_elevation_m=s$elevation_mean_m,county_u=0))
    rows[[length(rows)+1L]] <- as.data.frame(row,stringsAsFactors=FALSE)
    idx <- which(dat$landscape==g & dat$attribute==j)
    yy <- bs$long[idx,]
    stopifnot(all(yy$landscape==landscape),all(yy$attribute==bs$codes[j]))
    county_u <- dd[sel,sprintf('county_u[%d]',dat$county[idx]),drop=FALSE]
    log_mult <- county_u
    if(model=='elevation_adjusted') {
      log_mult <- log_mult + outer(dd[sel,sprintf('beta_elevation[%d]',j)],dat$elevation_z[idx])
    }
    plot_rate <- rate[sel]*exp(log_mult)
    mu <- c0+(U[sel]-c0)*(-expm1(-sweep(plot_rate,2,dat$age[idx],'*')))
    sig <- dd[sel,sprintf('sigma_y[%d,%d]',g,j)]
    set.seed(2026092800L+match(model,names(models))*100+g*20+j)
    yrep <- mu+matrix(rnorm(length(mu),sd=rep(sig,ncol(mu))),nrow=length(sel))
    lo <- apply(yrep,2,quantile,.025); hi <- apply(yrep,2,quantile,.975)
    pred <- colMeans(mu); res <- dat$y[idx]-pred
    elevation <- s$plots$elevation_m[match(yy$plot_id,s$plots$plot_id)]
    ppcs[[length(ppcs)+1L]] <- data.frame(model=model,landscape=landscape,
      attribute=bs$codes[j],label=bs$labels[j],n_plots=length(idx),
      coverage95=mean(dat$y[idx]>=lo & dat$y[idx]<=hi),RMSE=sqrt(mean(res^2)),
      residual_age_cor=safe_cor(res,yy$age),residual_elevation_cor=safe_cor(res,elevation),
      ppc_mean_upper_p=mean(rowMeans(yrep)>=mean(dat$y[idx])),
      ppc_SD_upper_p=mean(apply(yrep,1,sd)>=sd(dat$y[idx])))
    residuals[[length(residuals)+1L]] <- data.frame(model=model,plot_id=yy$plot_id,
      landscape=landscape,attribute=bs$codes[j],county=yy$county,age=yy$age,elevation_m=elevation,
      observed=dat$y[idx],predicted=pred,residual=res,
      standardized_residual=res/median(dd[,sprintf('sigma_y[%d,%d]',g,j)]),
      predictive_lower=lo,predictive_upper=hi)
  }
  for (j in 1:16) {
    rate_ratio <- dd[,sprintf('b[1,%d]',j)]/dd[,sprintf('b[2,%d]',j)]
    th <- times[[1]][,j]; tl <- times[[2]][,j]
    time_ratio <- tl/th
    tt <- extended_q3(time_ratio)
    row <- c(list(model=model,attribute=bs$codes[j],label=bs$labels[j]),
      pack(rate_ratio,'rate_ratio'),as.list(setNames(tt,c('T90_ratio_lower','T90_ratio_median','T90_ratio_upper'))),
      pack(rec30[[1]][,j]-rec30[[2]][,j],'R30_difference_pp'),
      list(probability_high_rate_faster=mean(rate_ratio>1),
        probability_high_T90_shorter=mean(th<tl),probability_T90_equal=mean(th==tl),
        probability_high_R30_larger=mean(rec30[[1]][,j]>rec30[[2]][,j]),
        probability_T90_ratio_undefined_both_zero=mean(th==0 & tl==0),
        probability_T90_ratio_positive_infinity=mean(th==0 & tl>0)))
    contrasts[[length(contrasts)+1L]] <- as.data.frame(row,stringsAsFactors=FALSE)
    if(model=='elevation_adjusted') {
      beta <- dd[,sprintf('beta_elevation[%d]',j)]
      row <- c(list(attribute=bs$codes[j],label=bs$labels[j]),pack(beta,'beta_per_SD'),
        pack(exp(beta),'rate_multiplier_per_SD'),pack(exp(beta*100/s$elevation_sd_m),'rate_multiplier_per_100m'),
        list(probability_beta_positive=mean(beta>0),elevation_SD_m=s$elevation_sd_m))
      beta_rows[[j]] <- as.data.frame(row,stringsAsFactors=FALSE)
      dependence[[j]] <- data.frame(attribute=bs$codes[j],label=bs$labels[j],
        beta_cor_log_rate_high=cor(beta,log(dd[,sprintf('b[1,%d]',j)])),
        beta_cor_log_rate_low=cor(beta,log(dd[,sprintf('b[2,%d]',j)])),
        beta_cor_U_high=cor(beta,dd[,sprintf('U[1,%d]',j)]),
        beta_cor_U_low=cor(beta,dd[,sprintf('U[2,%d]',j)]),
        beta_max_abs_cor_county=max(abs(cor(beta,dd[,sprintf('county_u[%d]',1:6)]))))
    }
  }
}
su <- do.call(rbind,rows); ct <- do.call(rbind,contrasts)
dg <- do.call(rbind,diagnostic_rows); pp <- do.call(rbind,ppcs)
rs <- do.call(rbind,residuals); be <- do.call(rbind,beta_rows)
p <- su[su$model=='primary',]; e <- su[su$model=='elevation_adjusted',]
e <- e[match(paste(p$landscape,p$attribute),paste(e$landscape,e$attribute)),]
stopifnot(nrow(p)==32L,nrow(e)==32L,!anyNA(e$attribute))
change <- data.frame(landscape=p$landscape,attribute=p$attribute,label=p$label,
  primary_lambda=p$lambda_median,elevation_lambda=e$lambda_median,
  lambda_median_change_percent=100*(e$lambda_median/p$lambda_median-1),
  primary_T90=p$T90_median,elevation_T90=e$T90_median,
  T90_median_change_percent=ifelse(p$T90_median>0,100*(e$T90_median/p$T90_median-1),NA_real_),
  T90_CrI_width_ratio=(e$T90_upper-e$T90_lower)/(p$T90_upper-p$T90_lower),
  primary_R30_pct=p$R30_pct_median,elevation_R30_pct=e$R30_pct_median,
  R30_change_pp=e$R30_pct_median-p$R30_pct_median)
fmt <- function(m,l,u,digits=1L) sprintf(paste0('%.',digits,'f (%.',digits,'f to %.',digits,'f)'),m,l,u)
pretty <- data.frame(Landscape=p$landscape,Attribute=p$label,
  Primary_T90_years=fmt(p$T90_median,p$T90_lower,p$T90_upper),
  Elevation_adjusted_T90_years=fmt(e$T90_median,e$T90_lower,e$T90_upper),
  Primary_lambda_per_year=fmt(p$lambda_median,p$lambda_lower,p$lambda_upper,4),
  Elevation_adjusted_lambda_per_year=fmt(e$lambda_median,e$lambda_lower,e$lambda_upper,4),
  Primary_R30_percent=fmt(p$R30_pct_median,p$R30_pct_lower,p$R30_pct_upper),
  Elevation_adjusted_R30_percent=fmt(e$R30_pct_median,e$R30_pct_lower,e$R30_pct_upper))
outputs <- list(recovery_summary=su,landscape_contrasts=ct,sampling_diagnostics=dg,
  posterior_predictive_checks=pp,conditional_residuals=rs,elevation_coefficients=be,
  posterior_parameter_correlations=do.call(rbind,dependence),model_comparison=change,
  comparison_readable=pretty)
for(nm in names(outputs)) write.csv(outputs[[nm]],file.path(root,'results',paste0(nm,'.csv')),row.names=FALSE)
overview <- do.call(rbind,lapply(names(models),function(model) {
  z <- ct[ct$model==model,]; r <- rs[rs$model==model,]
  data.frame(model=model,n_rate_CrI_above_one=sum(z$rate_ratio_lower>1),
    n_T90_ratio_CrI_above_one=sum(z$T90_ratio_lower>1,na.rm=TRUE),
    n_R30_difference_CrI_above_zero=sum(z$R30_difference_pp_lower>0),
    min_P_high_rate_faster=min(z$probability_high_rate_faster),
    min_P_high_T90_shorter=min(z$probability_high_T90_shorter),
    in_sample_predictive_coverage95=mean(r$observed>=r$predictive_lower & r$observed<=r$predictive_upper),
    conditional_RMSE=sqrt(mean(r$residual^2)))
}))
write.csv(overview,file.path(root,'results/overview.csv'),row.names=FALSE)
ef <- c('B','C','D','F','H','I','J')
energy <- do.call(rbind,lapply(names(models),function(model)do.call(rbind,lapply(c('high','low'),function(g) {
  z <- su[su$model==model & su$landscape==g & su$attribute %in% ef,]
  data.frame(model=model,landscape=g,T90_median_min=min(z$T90_median),T90_median_max=max(z$T90_median),
    lambda_median_min=min(z$lambda_median),lambda_median_max=max(z$lambda_median))
}))))
write.csv(energy,file.path(root,'results/energy_function_overview.csv'),row.names=FALSE)
stopifnot(identical(unname(tools::md5sum(protected)),unname(s$source_hashes)))
write_json(list(status='summarized',diagnostics=dg,overview=overview,energy_function=energy,
  max_abs_lambda_change_percent=max(abs(change$lambda_median_change_percent)),
  max_abs_T90_change_percent=max(abs(change$T90_median_change_percent),na.rm=TRUE),
  median_abs_T90_change_percent=median(abs(change$T90_median_change_percent),na.rm=TRUE),
  n_elevation_slope_CrI_exclude_zero=sum(be$beta_per_SD_lower>0 | be$beta_per_SD_upper<0),
  source_files_unchanged=TRUE,reference_elevation_m=s$elevation_mean_m,
  estimand='Typical county (u=0), pooled mean elevation; T90 reaches 90% of draw-specific U',
  cross_model_comparison='Descriptive changes between posterior medians; model draws not paired',
  extrapolation='T90 and 30-year predictions are model-based; observed ages1-29 high and1-22 low',
  target_definition='Landscape-specific intact targets; group-specific initial values retained'),
  file.path(root,'results/result_manifest.json'),pretty=TRUE,auto_unbox=TRUE,na='null')
print(dg);print(overview);print(energy)
print(change[,c('landscape','attribute','lambda_median_change_percent','T90_median_change_percent','R30_change_pp')])
print(be[,c('attribute','beta_per_SD_lower','beta_per_SD_median','beta_per_SD_upper')])
