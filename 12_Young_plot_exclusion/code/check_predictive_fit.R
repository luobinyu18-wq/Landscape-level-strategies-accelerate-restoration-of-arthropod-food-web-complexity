#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(rstan))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
root <- normalizePath(args[1],mustWork=TRUE)
dir.create(file.path(root,'results'),recursive=TRUE,showWarnings=FALSE)
primary <- normalizePath(file.path(root,'../01_Primary_recovery'),mustWork=TRUE)
s <- readRDS(file.path(root,'inputs/setup.rds'))
paths <- c(full_data=file.path(primary,'fits/distributional_AIG.rds'),
  exclude_years_1_to_5=file.path(root,'fits/exclude_years_1_to_5.rds'))
codes <- s$base_setup$codes
labels <- s$base_setup$labels
all_rows <- checks <- diagnostics_rows <- list()
for(name in names(paths)) {
  z <- readRDS(paths[[name]])
  stopifnot(isTRUE(z$diagnostics$summary$pass))
  d <- z$data
  long <- if(name=='full_data') s$base_setup$long else s$long
  stopifnot(identical(d$y,long$response),identical(d$age,long$age),nrow(long)==d$N)
  arr <- rstan::extract(z$fit,pars=c('b','U','county_u','sigma_y'),permuted=FALSE,inc_warmup=FALSE)
  dd <- matrix(arr,nrow=dim(arr)[1]*dim(arr)[2],dimnames=list(NULL,dimnames(arr)[[3]]))
  selected <- unique(round(seq(1,nrow(dd),length.out=2000L)))
  dd <- dd[selected,,drop=FALSE]
  set.seed(202609228L+match(name,names(paths)))
  mu <- sigma <- matrix(NA_real_,nrow(dd),d$N)
  for(i in seq_len(d$N)) {
    g <- d$landscape[i]; j <- d$attribute[i]; k <- d$county[i]
    rate <- dd[,sprintf('b[%d,%d]',g,j)]*exp(dd[,sprintf('county_u[%d]',k)])
    mu[,i] <- d$c[g,j]+(dd[,sprintf('U[%d,%d]',g,j)]-d$c[g,j])*(-expm1(-rate*d$age[i]))
    sigma[,i] <- dd[,sprintf('sigma_y[%d,%d]',g,j)]
  }
  yrep <- matrix(rnorm(length(mu),as.vector(mu),as.vector(sigma)),nrow(mu),ncol(mu))
  pred <- apply(yrep,2,quantile,probs=c(.025,.5,.975),names=FALSE)
  fitted <- apply(mu,2,median)
  rows <- data.frame(model=name,long,
    fitted_median=fitted,residual=d$y-fitted,
    standardized_residual=(d$y-fitted)/apply(sigma,2,median),
    predictive_lower=pred[1,],predictive_median=pred[2,],predictive_upper=pred[3,],
    inside_95_predictive=d$y>=pred[1,] & d$y<=pred[3,])
  all_rows[[name]] <- rows
  for(j in seq_along(codes)) for(g in c('high','low')) {
    ii <- which(long$attribute==codes[j] & long$landscape==g)
    scopes <- if(name=='full_data') c('all_observed_plots','common_retained_plots') else 'common_retained_plots'
    for(scope in scopes) {
      ix <- if(scope=='common_retained_plots') ii[long$age[ii]>5] else ii
      stopifnot(length(ix)>=3)
      yobs <- d$y[ix]
      ppmean <- rowMeans(yrep[,ix,drop=FALSE])
      ppsd <- apply(yrep[,ix,drop=FALSE],1,sd)
      checks[[length(checks)+1L]] <- data.frame(model=name,scope=scope,
        landscape=g,attribute=codes[j],label=labels[j],n=length(ix),
        coverage95=mean(rows$inside_95_predictive[ix]),
        RMSE=sqrt(mean(rows$residual[ix]^2)),
        residual_mean=mean(rows$residual[ix]),
        residual_age_spearman=cor(rows$residual[ix],long$age[ix],method='spearman'),
        ppc_mean_upper_p=mean(ppmean>=mean(yobs)),ppc_SD_upper_p=mean(ppsd>=sd(yobs)))
    }
  }
  dg <- z$diagnostics$summary
  diagnostics_rows[[name]] <- data.frame(model=name,dg)
}
rows <- do.call(rbind,all_rows)
checks <- do.call(rbind,checks)
write.csv(rows,file.path(root,'results/conditional_residuals.csv'),row.names=FALSE)
write.csv(checks,file.path(root,'results/posterior_predictive_checks.csv'),row.names=FALSE)
write.csv(do.call(rbind,diagnostics_rows),file.path(root,'results/sampling_diagnostics.csv'),row.names=FALSE)
facts <- do.call(rbind,lapply(names(paths),function(name) do.call(rbind,lapply(c('high','low'),function(g) {
  x <- rows[rows$model==name & rows$landscape==g & rows$age>5,]
  data.frame(model=name,landscape=g,scope='common_retained_plots',
    n_plots=length(unique(x$plot_id)),n_observations=nrow(x),
    coverage95=mean(x$inside_95_predictive),RMSE=sqrt(mean(x$residual^2)))
}))))
write.csv(facts,file.path(root,'results/common_plot_predictive_facts.csv'),row.names=FALSE)
print(do.call(rbind,diagnostics_rows),row.names=FALSE)
print(facts,row.names=FALSE)
cat('Conditional PPC checks completed. These are in-sample diagnostics, not independent predictive validation.\n')
