suppressPackageStartupMessages(library(rstan))
suppressPackageStartupMessages(library(posterior))
suppressPackageStartupMessages(library(jsonlite))
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)>=1)
root<-normalizePath(args[1]);parent<-dirname(root)
primary_dir<-file.path(parent,"01_Primary_recovery")
s<-readRDS(file.path(primary_dir,"inputs/setup.rds"));bs<-s$base_setup;dat<-s$data
stopifnot(identical(dim(dat$reference_location),c(2L,16L)),
 identical(dim(dat$reference_scale),c(2L,16L)),length(dat$reference_df)==2L,
 all(dat$reference_scale>0),all(dat$c>0),is.null(dat$c_max))
stan_path<-file.path(root,"code/functional_forms.stan")
stan_md5<-unname(tools::md5sum(stan_path))
curves<-c("exponential","logistic","power_tail")
for(folder in c("inputs","fits","results","figures"))dir.create(file.path(root,folder),showWarnings=FALSE)
diag_fit<-function(fit,depth) {
 detail<-posterior::summarise_draws(posterior::as_draws_array(as.array(fit)))
 sp<-get_sampler_params(fit,inc_warmup=FALSE)
 eb<-vapply(sp,function(x)mean(diff(x[,"energy__"])^2)/var(x[,"energy__"]),numeric(1))
 z<-data.frame(max_rhat=max(detail$rhat,na.rm=TRUE),min_ess_bulk=min(detail$ess_bulk,na.rm=TRUE),
 min_ess_tail=min(detail$ess_tail,na.rm=TRUE),
 divergences=sum(vapply(sp,function(x)sum(x[,"divergent__"]),numeric(1))),
 depth_hits=sum(vapply(sp,function(x)sum(x[,"treedepth__"]>=depth),numeric(1))),min_ebfmi=min(eb),
 nonfinite=sum(!is.finite(as.matrix(detail[,c("rhat","ess_bulk","ess_tail")]))))
 z$pass<-with(z,nonfinite==0 & max_rhat<1.01 & min_ess_bulk>400 & min_ess_tail>400 & divergences==0 & depth_hits==0 & min_ebfmi>.3)
 list(summary=z,parameters=detail,ebfmi=eb)
}
initial<-function(data,nchains) {
 center<-100*data$reference_location
 inverse<-as.logical(data$inverse)
 center[,inverse]<-100/data$reference_location[,inverse,drop=FALSE]
 gap<-pmax(center-data$c,5)
 function(chain_id=1L)list(b_unit=matrix(.5,data$G,data$J),
  mu_b=c(.05,.01),sigma_b=c(.01,.003),sigma_y=matrix(15,data$G,data$J),tau=.1,
  county_z=rep(0,data$K),delta_U=gap*exp(seq(-.02,.02,length.out=nchains)[chain_id]))
}
fit_job<-function(sm,data,key,cv=FALSE,seed_offset=0) {
 done<-file.path(root,"fits",paste0(key,".rds"))
 if(file.exists(done)) {
  x<-readRDS(done)
  stopifnot(isTRUE(x$diagnostics$summary$pass),identical(x$data,data),identical(x$stan_md5,stan_md5))
  return(x)
 }
 if(is.null(sm))sm<-load_compiled()
 for(attempt in seq_len(if(cv)3L else 2L)) {
  nch<-if(cv && attempt==1)4L else 8L
  iter<-if(cv) c(4000L,10000L,20000L)[attempt] else c(10000L,20000L)[attempt]
  ctl<-list(adapt_delta=if(attempt==1).995 else .999,max_treedepth=if(attempt==1)15L else 18L)
  seed<-2026092200L+seed_offset+attempt
  message("FITTING ",key," attempt ",attempt," ",format(Sys.time(),"%H:%M:%S"))
  start<-Sys.time()
  fit<-sampling(sm,data=data,chains=nch,cores=4L,iter=iter,warmup=iter/2,seed=seed,
   init=initial(data,nch),pars=c("b","mu_b","sigma_b","sigma_y","tau","county_u","county_z","b_unit","U","theta","delta_U"),
   control=ctl,refresh=0,save_warmup=FALSE)
  dg<-diag_fit(fit,ctl$max_treedepth)
  x<-list(fit=fit,data=data,key=key,diagnostics=dg,seed=seed,control=ctl,iterations=iter,chains=nch,
   stan_md5=stan_md5,target_specification="landscape_specific_uncertain_intact_mean",
   warmup=iter/2,elapsed_seconds=as.numeric(difftime(Sys.time(),start,units="secs")),attempt=attempt)
  saveRDS(x,file.path(root,"fits",paste0(key,"_attempt_",attempt,".rds")))
  write.csv(dg$summary,file.path(root,"results",paste0(key,"_diagnostics_attempt_",attempt,".csv")),row.names=FALSE)
  write.csv(dg$parameters,file.path(root,"results",paste0(key,"_parameters_attempt_",attempt,".csv")),row.names=FALSE)
  print(dg$summary)
  if(dg$summary$pass) {saveRDS(x,done);return(x)}
 }
 stop("Diagnostic gate failed: ",key)
}
mu_draws<-function(dd,d,curve) {
 nd<-nrow(dd);mu<-matrix(NA_real_,nd,d$N)
 for(g in 1:2)for(j in 1:16) {
  idx<-which(d$landscape==g & d$attribute==j);if(!length(idx))next
  U<-dd[,sprintf("U[%d,%d]",g,j)];c0<-d$c[g,j]
  b<-dd[,sprintf("b[%d,%d]",g,j)]
  z<-sweep(b*exp(dd[,sprintf("county_u[%d]",d$county[idx]),drop=FALSE]),2,d$age[idx],"*")
  if(curve=="exponential") m<-c0+(U-c0)*(-expm1(-z))
  else if(curve=="logistic") m<-U*plogis(log(c0/(U-c0))+z*log((U+c0)/c0)/log(2))
  else {z<-z/log(2);m<-c0+(U-c0)*z/(1+z)}
  mu[,idx]<-m
 }
 mu
}
q3<-function(x)as.numeric(quantile(x,c(.025,.5,.975),na.rm=TRUE))
ratio_q3<-function(x) {
 x<-sort(x[!is.na(x)]);if(!length(x))return(rep(NA_real_,3))
 vapply(c(.025,.5,.975),function(p) {
  h<-1+(length(x)-1)*p;i<-floor(h);k<-ceiling(h)
  if(i==k || x[i]==x[k])return(x[i])
  if(is.infinite(x[k]))return(Inf)
  x[i]+(h-i)*(x[k]-x[i])
 },numeric(1))
}
subset_data<-function(d,idx) {
 out<-d;out$N<-length(idx);for(nm in c("attribute","landscape","county","age","y"))out[[nm]]<-d[[nm]][idx];out
}
load_compiled<-function() {
 f<-file.path(root,"fits/compiled_model.rds")
 hf<-file.path(root,"fits/compiled_model_md5.txt")
 
 
 rstan_options(auto_write=FALSE)
 sm<-stan_model(file=stan_path,model_name="forms_landscape_specific_aig_county")
 saveRDS(sm,f);writeLines(stan_md5,hf);sm
}
