suppressPackageStartupMessages(library(rstan))
suppressPackageStartupMessages(library(posterior))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)>=1L)
root <- normalizePath(args[1],mustWork=TRUE)
modules <- if(length(args)>1L)args[-1] else c('19_Elevation_sensitivity','20_Landscape_diversity','21_Landscape_composition','22_Landscape_distance','06_Continuous_cover')
rstan_options(auto_write=FALSE)
options(mc.cores=4L)

diagnostics <- function(fit,depth,pars=NULL) {
  aa <- if(is.null(pars))as.array(fit) else as.array(fit,pars=pars)
  detail <- posterior::summarise_draws(posterior::as_draws_array(aa))
  sp <- rstan::get_sampler_params(fit,inc_warmup=FALSE)
  eb <- vapply(sp,function(x)mean(diff(x[,'energy__'])^2)/var(x[,'energy__']),numeric(1))
  z <- data.frame(max_rhat=max(detail$rhat,na.rm=TRUE),min_ess_bulk=min(detail$ess_bulk,na.rm=TRUE),
    min_ess_tail=min(detail$ess_tail,na.rm=TRUE),divergences=sum(vapply(sp,function(x)sum(x[,'divergent__']),numeric(1))),
    depth_hits=sum(vapply(sp,function(x)sum(x[,'treedepth__']>=depth),numeric(1))),min_ebfmi=min(eb),
    nonfinite=sum(!is.finite(as.matrix(detail[,c('rhat','ess_bulk','ess_tail')]))))
  z$pass <- with(z,nonfinite==0 & max_rhat<1.01 & min_ess_bulk>400 & min_ess_tail>400 & divergences==0 & depth_hits==0 & min_ebfmi>.3)
  list(summary=z,parameters=detail,ebfmi=eb)
}

for(module in modules) {
  work <- file.path(root,module)
  for(d in c('fits','results')) dir.create(file.path(work,d),recursive=TRUE,showWarnings=FALSE)
  setup_file <- file.path(work,'inputs/setup.rds')
  s <- readRDS(setup_file)
  file <- switch(substr(module,1,2),'06'='continuous_rate.stan','19'='elevation_recovery.stan',
                 '20'='landscape_diversity.stan','21'='landscape_composition.stan','22'='landscape_distance.stan')
  stan <- file.path(work,'code',file)
  protected <- c(setup_file,stan,file.path(work,'inputs/source_setup.rds'))
  hashes <- tools::md5sum(protected)
  compiled <- file.path(work,'fits/compiled_grouped_targets.rds')
  cache_hash <- file.path(work,'fits/compiled_stan_md5.txt')
  stan_md5 <- unname(tools::md5sum(stan))
  sm <- NULL
  load_model <- function() {
    if(is.null(sm)) {
      if(file.exists(compiled)&&file.exists(cache_hash)&&identical(readLines(cache_hash),stan_md5))sm<<-readRDS(compiled) else {
        message('COMPILING ',module,' ',format(Sys.time(),'%H:%M:%S'))
        sm <<- stan_model(file=stan,model_name=paste0('grouped_targets_',substr(module,1,2)))
        saveRDS(sm,compiled);writeLines(stan_md5,cache_hash)
      }
    }
    sm
  }
  if(startsWith(module,'06')) {
    jobs <- expand.grid(attribute=as.character(s$map$attribute),variant=c('primary','no_cover','wide_prior'),stringsAsFactors=FALSE)
    fit_job <- function(k) {
      job <- jobs[k,]; j<-match(job$attribute,s$map$attribute); wide<-job$variant=='wide_prior'
      d <- list(N=nrow(s$plots),K=6L,county=s$plots$county,age=s$plots$age,cover10=s$plots$cover10,
        y=s$Y[,j],c=s$anchors$c[j],G=2L,landscape=s$landscape,reference_location=s$reference_location[,j],
        reference_scale=s$reference_scale[,j],reference_df=s$reference_df,inverse=s$inverse[j],
        use_cover=as.integer(job$variant!='no_cover'),alpha_mean=log(.03),alpha_sd=if(wide)2 else 1.5,
        beta_sd=if(wide)1 else .5,county_sd_prior=if(wide)1 else .5,sigma_prior=if(wide)60 else 30)
      folder <- file.path(work,'analysis',job$variant,job$attribute);dir.create(folder,recursive=TRUE,showWarnings=FALSE)
      dest <- file.path(folder,'result.rds')
      if(file.exists(dest)) {
        old<-readRDS(dest);stopifnot(identical(old$data,d),identical(old$stan_md5,stan_md5),old$diagnostics$summary$pass)
        return(data.frame(attribute=job$attribute,variant=job$variant,status='verified'))
      }
      center <- if(d$inverse)100/d$reference_location else 100*d$reference_location
      init <- function()list(alpha=log(.03),beta_raw=0,county_sd=.2,county_z=rep(0,6),sigma=20,delta_U=pmax(5,center-d$c))
      pars <- c('alpha','beta_raw','county_sd','sigma','county_u','U','theta','delta_U')
      seed0 <- 2026091800L+j+100L*match(job$variant,c('primary','no_cover','wide_prior'))
      for(attempt in 1:2) {
        iter<-if(attempt==1)4000L else 8000L
        ctl<-list(adapt_delta=if(attempt==1).99 else .999,max_treedepth=if(attempt==1)15L else 18L)
        message('START ',module,' ',job$variant,' ',job$attribute,' attempt',attempt,' ',format(Sys.time(),'%H:%M:%S'))
        started<-Sys.time()
        fit<-sampling(load_model(),data=d,chains=4L,cores=1L,iter=iter,warmup=iter%/%2L,seed=seed0+attempt-1L,
          init=init,control=ctl,refresh=0,save_warmup=FALSE)
        dg<-diagnostics(fit,ctl$max_treedepth,pars)
        rr<-list(fit=fit,data=d,variant=job$variant,attribute=job$attribute,diagnostics=dg,stan_md5=stan_md5,
          iterations=iter,chains=4L,seed=seed0+attempt-1L,attempts=attempt,control=ctl,
          elapsed_seconds=as.numeric(difftime(Sys.time(),started,units='secs')))
        write.csv(dg$summary,file.path(folder,paste0('diagnostics_attempt_',attempt,'.csv')),row.names=FALSE)
        write.csv(dg$parameters,file.path(folder,paste0('parameter_diagnostics_attempt_',attempt,'.csv')),row.names=FALSE)
        if(dg$summary$pass){saveRDS(rr,dest);break}
        saveRDS(rr,file.path(folder,paste0('attempt_',attempt,'.rds')))
      }
      message('DONE ',module,' ',job$variant,' ',job$attribute,' pass=',dg$summary$pass)
      data.frame(attribute=job$attribute,variant=job$variant,status=if(dg$summary$pass)'passed'else'failed')
    }
    statuses <- parallel::mclapply(seq_len(nrow(jobs)),fit_job,mc.cores=4L,mc.preschedule=FALSE)
    saveRDS(statuses,file.path(work,'results/job_status.rds'))
    tab <- do.call(rbind,statuses);print(tab)
    stopifnot(all(tab$status %in% c('passed','verified')))
  } else {
    number <- substr(module,1,2)
    if(number=='19')jobs<-data.frame(variant='elevation_adjusted',keep='all',use=1L)
    if(number=='20')jobs<-data.frame(variant=c('all50_cover','all50_cover_diversity','positive42_cover','positive42_cover_diversity'),keep=c('all','all','positive','positive'),use=c(0L,1L,0L,1L))
    if(number=='21')jobs<-data.frame(variant=c('positive42_cover','positive42_composition','positive41_cover','positive41_composition'),keep=c('all','all','exclude41','exclude41'),use=c(0L,1L,0L,1L))
    if(number=='22')jobs<-data.frame(variant=c('positive42_cover','positive42_distance'),keep='all',use=c(0L,1L))
    long <- if(number=='19')s$primary_setup$base_setup$long else s$long
    for(k in seq_len(nrow(jobs))) {
      job<-jobs[k,];take<-rep(TRUE,nrow(long))
      if(job$keep=='positive')take<-s$plots$cover_percent[match(long$plot_id,s$plots$plot_id)]>0
      if(job$keep=='exclude41')take<-long$plot_id!='AG-41'
      d<-s$data
      observation_fields<-c('attribute','landscape','county','age','y','elevation_z','cover10','diversity_z','shrub_share_z','river_share_z','distance100')
      for(nm in intersect(observation_fields,names(d)))d[[nm]]<-d[[nm]][take]
      d$N<-sum(take)
      if(number=='20')d$use_diversity<-job$use
      if(number=='21')d$use_composition<-job$use
      if(number=='22')d$use_distance<-job$use
      dest<-file.path(work,'fits',paste0(job$variant,'.rds'))
      if(file.exists(dest)) {
        rr<-readRDS(dest);stopifnot(identical(rr$data,d),identical(rr$stan_md5,stan_md5),rr$diagnostics$summary$pass)
        message('VERIFIED ',module,' ',job$variant);next
      }
      
      if(number %in% c('21','22') && job$variant=='positive42_cover') {
        basefile<-file.path(root,'20_Landscape_diversity/fits/positive42_cover.rds')
        if(file.exists(basefile)) {
          rr<-readRDS(basefile)
          fields<-c('N','J','G','K','attribute','landscape','county','age','y','c','inverse','cover10','elevation_z','reference_location','reference_scale','reference_df')
          stopifnot(identical(rr$data[fields],d[fields]),identical(rr$plot_id,long$plot_id[take]),rr$diagnostics$summary$pass)
          rr$baseline_source<-basefile;rr$source_stan_md5<-rr$stan_md5;rr$stan_md5<-stan_md5;rr$data<-d
          saveRDS(rr,dest);message('REUSED EXACT MATCHED BASELINE ',module);next
        }
      }
      is_elevation<-number=='19'
      nchains<-if(is_elevation)8L else 4L
      center<-100*d$reference_location
      for(j in seq_len(d$J))if(d$inverse[j])center[,j]<-100/d$reference_location[,j]
      anchors<-if(is_elevation)d$c else matrix(rep(d$c,each=d$G),nrow=d$G)
      init<-function(chain_id=1L) {
        z<-seq(-.04,.04,length.out=nchains)[chain_id]
        if(is_elevation)return(list(b_unit=matrix(.5,d$G,d$J),mu_b=c(.05,.01),sigma_b=c(.01,.003),
          sigma_y=matrix(15,d$G,d$J),tau=.1,county_z=rep(0,d$K),
          delta_U=pmax(center-anchors,5)*exp(z),beta_elevation=rep(z,d$J)))
        out<-list(alpha=rep(log(.03)+z,d$J),beta_cover=rep(.3,d$J),beta_elevation=rep(0,d$J),
          sigma_y=matrix(15,d$G,d$J),tau=.15,county_z=rep(0,d$K),delta_U=pmax(center-anchors,5))
        if(number=='20')out$beta_diversity<-rep(0,d$J)
        if(number=='21'){out$beta_shrub<-rep(0,d$J);out$beta_river<-rep(0,d$J)}
        if(number=='22')out$beta_distance<-rep(0,d$J)
        out
      }
      pars<-if(is_elevation)c('b','mu_b','sigma_b','sigma_y','tau','county_u','county_z','b_unit','U','theta','delta_U','beta_elevation') else
        c('alpha','beta_cover','beta_elevation','sigma_y','tau','county_z','county_u','delta_U','U','theta',switch(number,'20'='beta_diversity','21'=c('beta_shrub','beta_river'),'22'='beta_distance'))
      seed0<-switch(number,'19'=2026092705L,'20'=2026092800L+10L*k+1L,'21'=2026092900L+10L*k+1L,'22'=2026092960L+k)
      for(attempt in 1:2) {
        iter<-(if(is_elevation)10000L else 8000L)*attempt
        ctl<-list(adapt_delta=if(attempt==1).995 else .999,max_treedepth=if(attempt==1)15L else 18L)
        message('START ',module,' ',job$variant,' attempt',attempt,' ',format(Sys.time(),'%H:%M:%S'))
        started<-Sys.time()
        fit<-sampling(load_model(),data=d,chains=nchains,cores=4L,iter=iter,warmup=iter%/%2L,seed=seed0+attempt-1L,
          init=init,pars=pars,save_warmup=FALSE,control=ctl,refresh=1000L)
        dg<-diagnostics(fit,ctl$max_treedepth)
        rr<-list(fit=fit,data=d,variant=job$variant,diagnostics=dg,source_hashes=hashes,stan_md5=stan_md5,
          iterations=iter,chains=nchains,warmup=iter%/%2L,seed=seed0+attempt-1L,control=ctl,
          elapsed_seconds=as.numeric(difftime(Sys.time(),started,units='secs')),attempt=attempt,plot_id=long$plot_id[take])
        write.csv(dg$summary,file.path(work,'results',paste0(job$variant,'_diagnostics_attempt_',attempt,'.csv')),row.names=FALSE)
        write.csv(dg$parameters,file.path(work,'results',paste0(job$variant,'_parameter_diagnostics_attempt_',attempt,'.csv')),row.names=FALSE)
        print(dg$summary)
        if(dg$summary$pass){saveRDS(rr,dest);break}
        saveRDS(rr,file.path(work,'fits',paste0(job$variant,'_failed_attempt_',attempt,'.rds')))
      }
      if(!dg$summary$pass)stop('Diagnostic gate not met: ',module,' ',job$variant)
      message('DONE ',module,' ',job$variant,' ',format(Sys.time(),'%H:%M:%S'))
    }
  }
  stopifnot(identical(tools::md5sum(protected),hashes))
  capture.output(sessionInfo(),file=file.path(work,'results/sessionInfo.txt'))
  message('MODULE COMPLETE ',module,' ',format(Sys.time(),'%H:%M:%S'))
}
