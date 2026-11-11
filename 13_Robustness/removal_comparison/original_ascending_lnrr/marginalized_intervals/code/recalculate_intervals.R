#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(rstan);library(posterior)})
args <- commandArgs(trailingOnly=TRUE)
base <- normalizePath(args[1],mustWork=TRUE)
old <- file.path(base,"original_ascending_lnrr")
out <- file.path(old,"marginalized_intervals")
for (d in c("fits","results","logs")) dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
options(mc.cores=4)
rstan_options(auto_write=FALSE)
levels_group <- c("LH","HH","ED","NG")
con <- file(file.path(out,"logs/run.log"),"wt")
sink(con,split=TRUE)
on.exit <- NULL
sm <- stan_model(file=file.path(out,"code/auc_lnrr_marginal.stan"))
all_groups <- all_contrasts <- all_diag <- list()
for (s in c("fixed_rewiring","fixed_extinction")) {
  path <- file.path(old,"inputs",paste0(s,"_original_model_data.csv"))
  d <- read.csv(path)
  stopifnot(!anyDuplicated(d$plot.ID),all(is.finite(d$lnRR)))
  g <- match(d$NO,levels_group)
  dat <- list(N=nrow(d),G=4L,group=g,y=d$lnRR)
  obsmeans <- sapply(levels_group,function(z)mean(d$lnRR[d$NO==z]))
  starts <- lapply(seq_len(4),function(k)list(b=unname(obsmeans),total_sd=.06+.01*k,angle=.2+.25*k))
  cat("Fitting",s,"with",nrow(d),"original plot-level observations\n");flush.console()
  fit <- sampling(sm,data=dat,chains=4,cores=4,iter=10000,warmup=1000,seed=14,
    init=starts,control=list(adapt_delta=.99,max_treedepth=12),refresh=2000)
  saveRDS(fit,file.path(out,"fits",paste0(s,"_marginal.rds")))
  dg <- as.data.frame(summarise_draws(as_draws_array(as.array(fit))))
  write.csv(dg,file.path(out,"results",paste0(s,"_parameter_diagnostics.csv")),row.names=FALSE)
  sp <- get_sampler_params(fit,inc_warmup=FALSE)
  diag <- data.frame(scenario=s,n=nrow(d),max_rhat=max(dg$rhat,na.rm=TRUE),
    min_bulk_ess=min(dg$ess_bulk,na.rm=TRUE),min_tail_ess=min(dg$ess_tail,na.rm=TRUE),
    divergences=sum(vapply(sp,function(x)sum(x[,"divergent__"]),numeric(1))),
    treedepth_hits=sum(vapply(sp,function(x)sum(x[,"treedepth__"]>=12),numeric(1))),
    min_ebfmi=min(vapply(sp,function(x)mean(diff(x[,"energy__"])^2)/var(x[,"energy__"]),numeric(1))))
  diag$pass <- with(diag,max_rhat<1.01 & min_bulk_ess>400 & min_tail_ess>400 & divergences==0 & treedepth_hits==0 & min_ebfmi>.3)
  all_diag[[s]] <- diag
  print(diag)
  b <- as.matrix(fit,pars="b")
  colnames(b) <- levels_group
  write.csv(b,file.path(out,"results",paste0(s,"_group_draws.csv")),row.names=FALSE)
  all_groups[[s]] <- do.call(rbind,lapply(seq_along(levels_group),function(j) {
    z <- b[,j]; q <- unname(quantile(z,c(.025,.975,.1,.9,.25,.75)))
    data.frame(scenario=s,group=levels_group[j],n=sum(g==j),observed_mean_lnRR=obsmeans[j],
      posterior_mean_lnRR=mean(z),posterior_median_lnRR=median(z),
      lower_95=q[1],upper_95=q[2],lower_80=q[3],upper_80=q[4],lower_50=q[5],upper_50=q[6],
      geometric_relative_change_percent=100*expm1(mean(z)),
      change_lower_95=100*expm1(q[1]),change_upper_95=100*expm1(q[2]),
      probability_below_zero=mean(z<0),diagnostics_passed=diag$pass)
  }))
  z <- b[,"HH"]-b[,"LH"];q <- unname(quantile(z,c(.025,.975)))
  all_contrasts[[s]] <- data.frame(scenario=s,contrast="HH minus LH in ln(Sorted/Random AUC)",
    posterior_mean=mean(z),posterior_median=median(z),lower_95=q[1],upper_95=q[2],
    probability_positive=mean(z>0),diagnostics_passed=diag$pass)
  write.csv(do.call(rbind,all_groups),file.path(out,"results/group_effects_credible_intervals.csv"),row.names=FALSE)
  write.csv(do.call(rbind,all_contrasts),file.path(out,"results/high_low_contrasts.csv"),row.names=FALSE)
  write.csv(do.call(rbind,all_diag),file.path(out,"results/model_diagnostics.csv"),row.names=FALSE)
}
capture.output(sessionInfo(),file=file.path(out,"results/session_info.txt"))
print(do.call(rbind,all_groups));print(do.call(rbind,all_contrasts))
cat("Input data and original simulation code unchanged. Exact marginal original-model posterior.\n")
sink();close(con)
stopifnot(all(do.call(rbind,all_diag)$pass))
