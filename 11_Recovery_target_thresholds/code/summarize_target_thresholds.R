#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(rstan))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
root <- normalizePath(args[1],mustWork=TRUE)
primary <- normalizePath(file.path(root,'../01_Primary_recovery'),mustWork=TRUE)
out <- file.path(root,'results')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
paths <- c(file.path(primary,'inputs/setup.rds'),file.path(primary,'fits/distributional_AIG.rds'))
hashes <- tools::md5sum(paths)
s <- readRDS(paths[1]);f <- readRDS(paths[2]);d <- as.matrix(f$fit)
stopifnot(isTRUE(f$diagnostics$summary$pass),identical(s$data$c,f$data$c))
codes <- s$base_setup$codes;labels <- s$base_setup$labels;nd<-nrow(d)
landscapes <- c('high','low');thresholds <- c(.80,.90,.95)
q3 <- function(x)as.numeric(quantile(x,c(.025,.5,.975),names=FALSE))
extended_q3 <- function(x) {
  x<-sort(x[!is.na(x)]);if(!length(x))return(rep(NA_real_,3))
  vapply(c(.025,.5,.975),function(p){h<-1+(length(x)-1)*p;i<-floor(h);k<-ceiling(h)
    if(i==k||x[i]==x[k])return(x[i]);if(is.infinite(x[k]))return(Inf)
    x[i]+(h-i)*(x[k]-x[i])},numeric(1))
}
times <- array(NA_real_,c(nd,2,16,3))
rows <- contrasts <- list();max_curve_error <- max_formula_error <- 0
for(k in seq_along(thresholds))for(g in 1:2)for(j in seq_along(codes)) {
  q<-thresholds[k];U<-d[,sprintf('U[%d,%d]',g,j)];b<-d[,sprintf('b[%d,%d]',g,j)];c0<-s$data$c[g,j]
  stopifnot(all(is.finite(U)),all(U>c0),all(b>0))
  reached<-c0>=q*U;t<-pmax(0,log((U-c0)/((1-q)*U))/b)
  t_alt<-pmax(0,(log1p(-c0/U)-log1p(-q))/b)
  max_formula_error<-max(max_formula_error,max(abs(t-t_alt)))
  achieved<-c0+(U-c0)*(-expm1(-b*t))
  if(any(!reached))max_curve_error<-max(max_curve_error,max(abs(achieved[!reached]/U[!reached]-q)))
  stopifnot(all(is.finite(t)),all(t>=0),all((t==0)==reached),all(achieved/U>=q-1e-12))
  times[,g,j,k]<-t;qt<-q3(t);qb<-q3(b)
  rows[[length(rows)+1]]<-data.frame(threshold=q,threshold_percent=100*q,landscape=landscapes[g],
    attribute=codes[j],label=labels[j],n_joint_draws=nd,c_fixed=c0,
    time_lower_years=qt[1],time_median_years=qt[2],time_upper_years=qt[3],
    probability_time_zero=mean(reached),zero_draw_count=sum(reached),
    lambda_lower=qb[1],lambda_median=qb[2],lambda_upper=qb[3])
}
stopifnot(max_formula_error<1e-8,max_curve_error<1e-12,
  all(times[,,,1]<=times[,,,2]),all(times[,,,2]<=times[,,,3]))
for(k in seq_along(thresholds))for(j in seq_along(codes)) {
  h<-times[,1,j,k];l<-times[,2,j,k];dif<-q3(l-h);ratio<-extended_q3(l/h)
  contrasts[[length(contrasts)+1]]<-data.frame(threshold=thresholds[k],attribute=codes[j],label=labels[j],
    low_minus_high_lower_years=dif[1],low_minus_high_median_years=dif[2],low_minus_high_upper_years=dif[3],
    probability_high_shorter=mean(h<l),probability_equal=mean(h==l),probability_high_longer=mean(h>l),
    probability_ratio_undefined=mean(h==0&l==0),probability_ratio_infinite=mean(h==0&l>0),
    low_over_high_ratio_lower=ratio[1],low_over_high_ratio_median=ratio[2],low_over_high_ratio_upper=ratio[3])
}
su<-do.call(rbind,rows);ct<-do.call(rbind,contrasts)
ref<-subset(read.csv(file.path(primary,'results/recovery_summary.csv')),model=='landscape_target')
checks<-do.call(rbind,lapply(seq_len(nrow(ref)),function(i){
  x<-su[su$threshold==.9&su$landscape==ref$landscape[i]&su$attribute==ref$attribute[i],]
  error<-max(abs(unlist(x[c('time_lower_years','time_median_years','time_upper_years')])-
    unlist(ref[i,c('T90_lower','T90_median','T90_upper')])))
  data.frame(landscape=ref$landscape[i],attribute=ref$attribute[i],max_absolute_error=error,pass=error<1e-8)
}))
stopifnot(all(checks$pass))
for(g in landscapes) {
  tab<-data.frame(Attribute=labels)
  for(q in thresholds){x<-su[su$landscape==g&su$threshold==q,];x<-x[match(codes,x$attribute),]
    tab[[paste0(100*q,'%')]]<-sprintf('%.1f (%.1f-%.1f)',x$time_median_years,x$time_lower_years,x$time_upper_years)}
  write.csv(tab,file.path(out,paste0('readable_',g,'_cover.csv')),row.names=FALSE)
}
write.csv(su,file.path(out,'threshold_recovery_summary.csv'),row.names=FALSE)
write.csv(ct,file.path(out,'threshold_landscape_contrasts.csv'),row.names=FALSE)
write.csv(su[su$probability_time_zero>0,],file.path(out,'zero_time_exceptions.csv'),row.names=FALSE)
summary_checks<-data.frame(posterior_draws=nd,max_formula_error=max_formula_error,max_attainment_error=max_curve_error,
    T90_checks_pass=all(checks$pass))
stopifnot(identical(tools::md5sum(paths),hashes))
print(su[su$probability_time_zero>0,c('threshold','landscape','attribute','probability_time_zero')])
message('Saved 80%, 90% and 95% threshold summaries.')
