suppressPackageStartupMessages(library(rstan))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
root <- normalizePath(args[1],mustWork=TRUE)
s <- readRDS(file.path(root,'inputs/setup.rds'))
bs <- s$base_setup
fits <- list(landscape_target=readRDS(file.path(root,'fits/distributional_AIG.rds')))
stopifnot(all(vapply(fits,function(x)isTRUE(x$diagnostics$summary$pass),logical(1))))
probs <- c(.025,.5,.975)
q3 <- function(x) {
  stopifnot(length(x)>0,all(is.finite(x)))
  as.numeric(quantile(x,probs,names=FALSE))
}
qx <- function(x) {
  x <- sort(x[!is.na(x)])
  if(!length(x))return(rep(NA_real_,3))
  vapply(probs,function(p){
    h<-1+(length(x)-1)*p; i<-floor(h); k<-ceiling(h)
    if(i==k||x[i]==x[k])return(x[i])
    if(is.infinite(x[k]))return(Inf)
    x[i]+(h-i)*(x[k]-x[i])
  },numeric(1))
}
qcols <- function(x,prefix) setNames(as.list(q3(x)),paste0(prefix,c('_lower','_median','_upper')))
cor_safe <- function(x,y)if(sd(x)>0&&sd(y)>0)cor(x,y)else NA_real_
summary_rows <- contrasts <- reference_rows <- ppc_rows <- residual_rows <- trajectory_rows <- diagnostic_rows <- list()
for(model in names(fits)) {
  obj <- fits[[model]]
  d <- obj$data
  for(n in c('N','J','G','K','attribute','landscape','county','age','y','c','inverse','county_prior_scale'))
    stopifnot(identical(d[[n]],s$data[[n]]))
  dd <- as.matrix(obj$fit)
  nd <- nrow(dd)
  pred_idx <- seq_len(nd)
  curve_idx <- unique(round(seq(1,nd,length.out=min(8000L,nd))))
  times <- rates <- targets <- vector('list',2)
  diagnostic_rows[[model]] <- data.frame(model=model,obj$diagnostics$summary)
  for(g in 1:2) {
    group <- c('high','low')[g]
    times[[g]] <- rates[[g]] <- targets[[g]] <- matrix(NA_real_,nd,16)
    for(j in seq_along(bs$codes)) {
      code <- bs$codes[j]
      rate <- dd[,sprintf('b[%d,%d]',g,j)]
      uname <- sprintf('U[%d,%d]',g,j)
      tname <- sprintf('theta[%d,%d]',g,j)
      U <- dd[,uname]; theta <- dd[,tname]
      initial <- d$c[g,j]; gap <- U-initial
      stopifnot(all(gap>0),all(rate>0),all(theta>0),
                max(abs(U-if(d$inverse[j])100/theta else 100*theta))<1e-8)
      time <- pmax(0,log(gap/(.1*U))/rate)
      y30 <- initial+gap*(-expm1(-30*rate))
      p30 <- 100*y30/U
      increase30 <- 100*(y30-initial)/U
      target_raw <- theta*s$common_raw_mean[j]
      times[[g]][,j] <- time; rates[[g]][,j] <- rate; targets[[g]][,j] <- target_raw
      row <- data.frame(model=model,landscape=group,attribute=code,label=bs$labels[j],
                        n_restored=sum(bs$plots$landscape==group),
                        n_intact=sum(s$intact_landscape$landscape==group),
                        initial_common_scale=initial)
      row <- cbind(row,as.data.frame(c(qcols(rate,'lambda'),qcols(time,'T90'),qcols(p30,'P30'),
                       qcols(y30,'Y30_common'),qcols(increase30,'increase30_pp'),qcols(U,'U'),qcols(target_raw,'AIG_raw'))))
      row$probability_T90_zero <- mean(time==0)
      row$cor_AIG_lambda <- cor_safe(target_raw,rate)
      row$cor_AIG_T90 <- cor_safe(target_raw,time)
      row$estimand <- 'county_effect_zero; T90_and_P30_relative_to_own_draw_target'
      summary_rows[[length(summary_rows)+1]] <- row
      for(scale in c('own_target_percent','common_response_scale')) {
        years <- 0:120
        ym <- initial+gap[curve_idx]*(-expm1(-outer(rate[curve_idx],years)))
        if(scale=='own_target_percent')ym <- 100*ym/U[curve_idx]
        q <- t(apply(ym,2,quantile,probs=probs,names=FALSE))
        trajectory_rows[[length(trajectory_rows)+1]] <- data.frame(model=model,landscape=group,
          attribute=code,label=bs$labels[j],age=years,lower=q[,1],median=q[,2],upper=q[,3],scale=scale)
      }
      yy <- bs$long[bs$long$landscape==group & bs$long$attribute==code,]
      u <- dd[pred_idx,sprintf('county_u[%d]',yy$county),drop=FALSE]
      lambda <- rate[pred_idx]*exp(u)
      mu <- initial+gap[pred_idx]*(-expm1(-sweep(lambda,2,yy$age,'*')))
      sig <- dd[pred_idx,sprintf('sigma_y[%d,%d]',g,j)]
      set.seed(2026111120L+g*20L+j)
      yrep <- mu+matrix(rnorm(length(mu),sd=rep(sig,ncol(mu))),nrow=length(pred_idx))
      pi <- apply(yrep,2,quantile,c(.025,.975))
      predicted <- colMeans(mu); resid <- yy$response-predicted
      means <- rowMeans(yrep); sds <- apply(yrep,1,sd)
      mu_bar <- rowMeans(mu); mean_se <- sig/sqrt(ncol(mu))
      mean_bracket <- range(mu_bar-10*mean_se,mu_bar+10*mean_se)
      mean_q <- vapply(probs,function(p)uniroot(function(z)
        mean(pnorm((z-mu_bar)/mean_se))-p,interval=mean_bracket,tol=1e-9)$root,numeric(1))
      sd_q <- q3(sds)
      ppc_rows[[length(ppc_rows)+1]] <- data.frame(model=model,landscape=group,attribute=code,label=bs$labels[j],
        n_plots=nrow(yy),coverage95=mean(yy$response>=pi[1,]&yy$response<=pi[2,]),RMSE=sqrt(mean(resid^2)),
        observed_mean=mean(yy$response),predictive_mean_lower=mean_q[1],predictive_mean_upper=mean_q[3],
        observed_SD=sd(yy$response),predictive_SD_lower=sd_q[1],predictive_SD_upper=sd_q[3],
        mean_in_95_interval=mean(yy$response)>=mean_q[1]&mean(yy$response)<=mean_q[3],
        SD_in_95_interval=sd(yy$response)>=sd_q[1]&sd(yy$response)<=sd_q[3],
        ppc_mean_upper_p=mean(pnorm((mean(yy$response)-mu_bar)/mean_se,lower.tail=FALSE)),
        ppc_SD_upper_p=mean(sds>=sd(yy$response)),
        residual_age_correlation=cor_safe(resid,yy$age))
      residual_rows[[length(residual_rows)+1]] <- data.frame(model=model,
        yy[,c('plot_id','landscape','county','age','attribute')],observed=yy$response,
        predicted=predicted,residual=resid,standardized_residual=resid/median(sig),
        predictive_lower=pi[1,],predictive_upper=pi[2,])
      if(model=='landscape_target') {
        ref <- s$reference_summary[s$reference_summary$landscape==group&s$reference_summary$attribute==code,]
        center <- ref$reference_location; sc <- ref$reference_scale; df <- ref$reference_df
        lo <- if(d$inverse[j])0 else initial/100
        hi <- if(d$inverse[j])100/initial else Inf
        Flo <- pt((lo-center)/sc,df); Fhi <- pt((hi-center)/sc,df)
        tq <- center+sc*qt(Flo+probs*(Fhi-Flo),df)
        ref$reference_raw_lower <- tq[1]*s$common_raw_mean[j]
        ref$reference_raw_median <- tq[2]*s$common_raw_mean[j]
        ref$reference_raw_upper <- tq[3]*s$common_raw_mean[j]
        ref$posterior_raw_lower <- row$AIG_raw_lower
        ref$posterior_raw_median <- row$AIG_raw_median
        ref$posterior_raw_upper <- row$AIG_raw_upper
        ref$posterior_median_change_percent <- 100*(row$AIG_raw_median/ref$AIG_raw_mean-1)
        ref$cor_AIG_lambda <- row$cor_AIG_lambda
        ref$cor_AIG_T90 <- row$cor_AIG_T90
        reference_rows[[length(reference_rows)+1]] <- ref
      }
    }
  }
  for(j in seq_along(bs$codes)) {
    rr <- rates[[1]][,j]/rates[[2]][,j]
    th <- times[[1]][,j]; tl <- times[[2]][,j]
    tr <- qx(tl/th)
    ar <- targets[[1]][,j]/targets[[2]][,j]
    contrasts[[length(contrasts)+1]] <- cbind(data.frame(model=model,attribute=bs$codes[j],label=bs$labels[j]),
      as.data.frame(c(qcols(rr,'rate_ratio_high_low'),qcols(tl-th,'T90_difference_low_high'),qcols(ar,'AIG_ratio_high_low'))),
      data.frame(T90_ratio_low_high_lower=tr[1],T90_ratio_low_high_median=tr[2],T90_ratio_low_high_upper=tr[3],
        probability_high_rate_faster=mean(rr>1),probability_high_T90_shorter=mean(th<tl),
        probability_T90_equal=mean(th==tl),probability_both_T90_zero=mean(th==0&tl==0),
        probability_T90_ratio_infinite=mean(th==0&tl>0),probability_high_target_greater=mean(ar>1)))
  }
}
out <- file.path(root,'results')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
su <- do.call(rbind,summary_rows); ct <- do.call(rbind,contrasts); pp <- do.call(rbind,ppc_rows)
write.csv(su,file.path(out,'recovery_summary.csv'),row.names=FALSE)
write.csv(ct,file.path(out,'landscape_contrasts.csv'),row.names=FALSE)
write.csv(do.call(rbind,reference_rows),file.path(out,'intact_targets_posterior.csv'),row.names=FALSE)
write.csv(pp,file.path(out,'posterior_predictive_checks.csv'),row.names=FALSE)
rs <- do.call(rbind,residual_rows)
write.csv(rs,file.path(out,'conditional_residuals.csv'),row.names=FALSE)
write.csv(do.call(rbind,trajectory_rows),file.path(out,'trajectories.csv'),row.names=FALSE)
write.csv(do.call(rbind,diagnostic_rows),file.path(out,'sampling_diagnostics.csv'),row.names=FALSE)
ef <- c('B','C','D','F','H','I','J')
overview <- do.call(rbind,lapply(names(fits),function(m)do.call(rbind,lapply(c('high','low'),function(g){
  z <- su[su$model==m&su$landscape==g&su$attribute%in%ef,]
  data.frame(model=m,landscape=g,n_attributes=nrow(z),T90_median_min=min(z$T90_median),T90_median_max=max(z$T90_median),
    T90_lower_min=min(z$T90_lower),T90_upper_max=max(z$T90_upper),P30_median_min=min(z$P30_median),P30_median_max=max(z$P30_median))
}))))
write.csv(overview,file.path(out,'energy_function_overview.csv'),row.names=FALSE)
rs$covered95 <- as.numeric(rs$observed>=rs$predictive_lower&rs$observed<=rs$predictive_upper)
rs$squared_residual <- rs$residual^2
pp_over <- aggregate(cbind(covered95,squared_residual)~model+landscape,rs,mean)
names(pp_over)[names(pp_over)=='covered95'] <- 'coverage95'
pp_over$pooled_RMSE <- sqrt(pp_over$squared_residual)
pp_over$squared_residual <- NULL
write.csv(pp_over,file.path(out,'predictive_overview.csv'),row.names=FALSE)
print(overview)
print(ct[ct$model=='landscape_target',c('label','rate_ratio_high_low_lower','rate_ratio_high_low_median',
  'rate_ratio_high_low_upper','probability_high_rate_faster','probability_high_T90_shorter')])
message('Summary complete.')
