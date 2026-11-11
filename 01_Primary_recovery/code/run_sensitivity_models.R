suppressPackageStartupMessages(library(rstan))
suppressPackageStartupMessages(library(posterior))
args<-commandArgs(TRUE);stopifnot(length(args)%in%c(1,2))
root<-normalizePath(args[1]);pr<-file.path(root,'01_Primary_recovery')
for(mod in c('02_Prior_sensitivity','04_Cover_thresholds','05_AIG_SD_sensitivity','12_Young_plot_exclusion'))
 for(d in c('inputs','fits','results'))dir.create(file.path(root,mod,d),recursive=TRUE,showWarnings=FALSE)
s<-readRDS(file.path(pr,'inputs/setup.rds'));bs<-s$base_setup
ref<-read.csv(file.path(pr,'inputs/intact_plot_values.csv'),check.names=FALSE)
ref<-ref[match(s$intact_landscape$plot_id,ref$plot_id),]
stopifnot(identical(ref$plot_id,s$intact_landscape$plot_id))
diag_fit<-function(fit,depth){
 det<-posterior::summarise_draws(posterior::as_draws_array(as.array(fit)))
 sp<-get_sampler_params(fit,inc_warmup=FALSE)
 eb<-vapply(sp,function(z)mean(diff(z[,'energy__'])^2)/var(z[,'energy__']),numeric(1))
 d<-data.frame(max_rhat=max(det$rhat,na.rm=TRUE),min_ess_bulk=min(det$ess_bulk,na.rm=TRUE),min_ess_tail=min(det$ess_tail,na.rm=TRUE),divergences=sum(vapply(sp,function(z)sum(z[,'divergent__']),numeric(1))),depth_hits=sum(vapply(sp,function(z)sum(z[,'treedepth__']>=depth),numeric(1))),min_ebfmi=min(eb),nonfinite=sum(!is.finite(as.matrix(det[,c('rhat','ess_bulk','ess_tail')]))))
 d$pass<-with(d,nonfinite==0&max_rhat<1.01&min_ess_bulk>400&min_ess_tail>400&divergences==0&depth_hits==0&min_ebfmi>.3)
 list(summary=d,parameters=det,ebfmi=eb)
}
reference_for<-function(groups){
 loc<-scale<-matrix(NA_real_,2,16);n<-tabulate(match(groups,c('high','low')),2)
 stopifnot(all(n>=2))
 rows<-list()
 for(g in 1:2)for(j in 1:16){
  z<-ref[[bs$codes[j]]][groups==c('high','low')[g]]
  loc[g,j]<-mean(z)/s$common_raw_mean[j];scale[g,j]<-sd(z)/(sqrt(n[g])*s$common_raw_mean[j])
  rows[[length(rows)+1]]<-data.frame(landscape=c('high','low')[g],attribute=bs$codes[j],label=bs$labels[j],n=n[g],raw_mean=mean(z),raw_sd=sd(z),common_raw_mean=s$common_raw_mean[j],reference_location=loc[g,j],reference_scale=scale[g,j],reference_df=n[g]-1)
 }
 list(location=loc,scale=scale,df=n-1,summary=do.call(rbind,rows))
}
dir.create(file.path(pr,'generated'),recursive=TRUE,showWarnings=FALSE)
jobs<-list()
for(v in c('broader_mu','broader_sigma','broader_both')){
 d<-s$data;d$mean_rate_prior_sd<-if(v%in%c('broader_mu','broader_both')) .10 else .02
 d$among_attribute_prior_scale<-if(v%in%c('broader_sigma','broader_both')) .05 else .01
 jobs[[paste0('prior_',v)]]<-list(mod='02_Prior_sensitivity',key=v,data=d,stan='prior_sensitivity.stan')
}
cuts<-quantile(bs$plots$cover_percent,c(.33,.50,.67),type=7)
membership<-bs$plots;igroup<-s$intact_landscape
for(i in 1:3){
 v<-c('q33','q50','q67')[i];d<-s$data
 membership[[v]]<-ifelse(membership$cover_percent>cuts[i],'high','low')
 igroup[[v]]<-ifelse(igroup$cover_percent>cuts[i],'high','low')
 d$landscape<-match(membership[[v]][match(bs$long$plot_id,membership$plot_id)],c('high','low'))
 r<-reference_for(igroup[[v]]);d$reference_location<-r$location;d$reference_scale<-r$scale;d$reference_df<-r$df
 write.csv(r$summary,file.path(root,'04_Cover_thresholds/inputs',paste0(v,'_intact_reference.csv')),row.names=FALSE)
 jobs[[v]]<-list(mod='04_Cover_thresholds',key=v,data=d,stan='distributional_aig.stan')
}
write.csv(membership,file.path(root,'04_Cover_thresholds/inputs/plot_membership.csv'),row.names=FALSE)
write.csv(igroup,file.path(root,'04_Cover_thresholds/inputs/intact_membership.csv'),row.names=FALSE)
write.csv(data.frame(scenario=c('q33','q50','q67'),percentile=c(33,50,67),cutoff_percent=cuts),file.path(root,'04_Cover_thresholds/inputs/threshold_definitions.csv'),row.names=FALSE)
d<-s$data;keep<-d$age>5
for(nm in c('attribute','landscape','county','age','y'))d[[nm]]<-d[[nm]][keep]
d$N<-sum(keep);stopifnot(d$N==512,all(table(bs$long$plot_id[keep])==16))
jobs[['exclusion']]<-list(mod='12_Young_plot_exclusion',key='exclude_years_1_to_5',data=d,stan='distributional_aig.stan')
r<-reference_for(s$intact_landscape$landscape)
targets<-list()
for(v in c('minus_SD','mean','plus_SD')){
 shift<-c(minus_SD=-1,mean=0,plus_SD=1)[v]
 z<-r$summary;z$raw_target<-z$raw_mean+shift*z$raw_sd
 z$U<-ifelse(z$attribute%in%bs$codes[as.logical(s$data$inverse)],100*z$common_raw_mean/z$raw_target,100*z$raw_target/z$common_raw_mean)
 U<-matrix(z$U,nrow=2,byrow=TRUE);d<-s$data;d$a<-U-d$c
 stopifnot(all(z$raw_target>0),all(d$a>0))
 targets[[v]]<-cbind(scenario=v,z)
 jobs[[paste0('fixed_',v)]]<-list(mod='05_AIG_SD_sensitivity',key=v,data=d,stan='county_recovery.stan',U=U)
}
write.csv(do.call(rbind,targets),file.path(root,'05_AIG_SD_sensitivity/inputs/scenario_targets.csv'),row.names=FALSE)
saveRDS(jobs,file.path(root,'01_Primary_recovery/generated/sensitivity_jobs.rds'))
selected<-if(length(args)==2)strsplit(args[2],',',fixed=TRUE)[[1]] else names(jobs)
stopifnot(all(selected%in%names(jobs)))
rstan_options(auto_write=FALSE);compiled<-list()
for(i in seq_along(jobs)){
 if(!names(jobs)[i]%in%selected)next
 job<-jobs[[i]];out<-file.path(root,job$mod);dat<-job$data
 saveRDS(list(data=dat,U=job$U,base_setup=bs),file.path(out,'inputs',paste0(job$key,'_setup.rds')))
 done<-file.path(out,'fits',paste0(job$key,'.rds'))
 if(file.exists(done)){cached<-readRDS(done);stopifnot(cached$diagnostics$summary$pass,identical(cached$data,dat));rm(cached);next}
 if(names(jobs)[i]=='q33'&&any(dat$reference_scale==0)){
  status<-system2(file.path(R.home('bin'),'Rscript'),c(shQuote(file.path(out,'code/run_q33.R')),shQuote(out)))
  stopifnot(status==0,file.exists(done));cached<-readRDS(done)
  stopifnot(cached$diagnostics$summary$pass,identical(cached$data,dat));rm(cached);next
 }
 st<-file.path(out,'code',job$stan);key<-unname(tools::md5sum(st))
 if(is.null(compiled[[key]]))compiled[[key]]<-stan_model(file=st,model_name=paste0('sensitivity_',i))
 fixed<-!is.null(job$U)
 initial<-function(chain_id=1L){
  ini<-list(b_unit=matrix(.5,dat$G,dat$J),mu_b=c(.05,.01),sigma_b=c(.01,.003),sigma_y=matrix(15,dat$G,dat$J),tau=.1,county_z=rep(0,dat$K))
  if(!fixed){u<-100*dat$reference_location;u[,as.logical(dat$inverse)]<-100/dat$reference_location[,as.logical(dat$inverse)];ini$delta_U<-pmax(u-dat$c,5)*exp(seq(-.03,.03,length.out=8)[chain_id])}
  ini
 }
 for(attempt in 1:2){
  iter<-if(attempt==1)10000L else 20000L
  ctl<-list(adapt_delta=if(attempt==1).995 else .999,max_treedepth=if(attempt==1)15L else 18L)
  message('FITTING ',names(jobs)[i],' ',format(Sys.time(),'%H:%M:%S'))
  t0<-Sys.time();seed<-2026110900L+i*10L+attempt
  pars<-c('b','mu_b','sigma_b','sigma_y','tau','county_u','county_z','b_unit')
  if(!fixed)pars<-c(pars,'U','theta','delta_U')
  fit<-sampling(compiled[[key]],data=dat,chains=8,cores=4,iter=iter,warmup=iter/2,seed=seed,init=initial,pars=pars,save_warmup=FALSE,control=ctl,refresh=0)
  dg<-diag_fit(fit,ctl$max_treedepth)
  ans<-list(fit=fit,data=dat,U=job$U,variant=job$key,diagnostics=dg,seed=seed,control=ctl,iterations=iter,warmup=iter/2,chains=8,attempt=attempt,elapsed_seconds=as.numeric(difftime(Sys.time(),t0,units='secs')))
  saveRDS(ans,file.path(out,'fits',paste0(job$key,'_attempt_',attempt,'.rds')))
  write.csv(dg$summary,file.path(out,'results',paste0(job$key,'_diagnostics.csv')),row.names=FALSE)
  print(dg$summary)
  if(dg$summary$pass){saveRDS(ans,done);break}
 }
 if(!dg$summary$pass)stop('Diagnostic gate failed: ',names(jobs)[i])
 message('COMPLETED ',names(jobs)[i],' ',format(Sys.time(),'%H:%M:%S'))
}
capture.output(sessionInfo(),file=file.path(root,'01_Primary_recovery/generated/sensitivity_sessionInfo.txt'))
