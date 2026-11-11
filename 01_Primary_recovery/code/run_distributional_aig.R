suppressPackageStartupMessages(library(rstan))
suppressPackageStartupMessages(library(posterior))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
root <- normalizePath(args[1],mustWork=TRUE)
for (d in c('fits','results')) dir.create(file.path(root,d),recursive=TRUE,showWarnings=FALSE)
s <- readRDS(file.path(root,'inputs/setup.rds'))
dat <- s$data
protected <- c(file.path(root,'inputs/setup.rds'),file.path(root,'code/distributional_aig.stan'))
hashes <- tools::md5sum(protected)
diagnostics <- function(fit,depth) {
  detail <- posterior::summarise_draws(posterior::as_draws_array(as.array(fit)))
  sp <- rstan::get_sampler_params(fit,inc_warmup=FALSE)
  eb <- vapply(sp,function(x)mean(diff(x[,'energy__'])^2)/var(x[,'energy__']),numeric(1))
  z <- data.frame(max_rhat=max(detail$rhat,na.rm=TRUE),min_ess_bulk=min(detail$ess_bulk,na.rm=TRUE),
    min_ess_tail=min(detail$ess_tail,na.rm=TRUE),divergences=sum(vapply(sp,function(x)sum(x[,'divergent__']),numeric(1))),
    depth_hits=sum(vapply(sp,function(x)sum(x[,'treedepth__']>=depth),numeric(1))),min_ebfmi=min(eb),
    nonfinite=sum(!is.finite(as.matrix(detail[,c('rhat','ess_bulk','ess_tail')]))))
  z$pass <- with(z,nonfinite==0 & max_rhat<1.01 & min_ess_bulk>400 & min_ess_tail>400 &
    divergences==0 & depth_hits==0 & min_ebfmi>.3)
  list(summary=z,parameters=detail,ebfmi=eb)
}
done <- file.path(root,'fits/distributional_AIG.rds')
if(file.exists(done)) { existing <- readRDS(done); stopifnot(identical(existing$data,dat),existing$diagnostics$summary$pass); message('Saved model verified.'); quit(save='no',status=0) }
rstan_options(auto_write=FALSE)
message('COMPILING ',format(Sys.time(),'%H:%M:%S'))
sm <- rstan::stan_model(file=protected[2],model_name='landscape_specific_aig')
saveRDS(sm,file.path(root,'fits/compiled_model.rds'))
initial <- function(chain_id=1L) {
  center <- 100*dat$reference_location
  center[,as.logical(dat$inverse)] <- 100/dat$reference_location[,as.logical(dat$inverse)]
  gap <- pmax(center-dat$c,5)*exp(seq(-.03,.03,length.out=8)[chain_id])
  list(b_unit=matrix(.5,dat$G,dat$J),mu_b=c(.05,.01),sigma_b=c(.01,.003),
       sigma_y=matrix(15,dat$G,dat$J),tau=.1,county_z=rep(0,dat$K),delta_U=gap)
}
for(attempt in 1:2) {
  iter <- if(attempt==1)10000L else 20000L
  warmup <- iter%/%2L
  ctl <- list(adapt_delta=if(attempt==1).995 else .999,max_treedepth=if(attempt==1)15L else 18L)
  seed <- 2026110900L+attempt
  message('SAMPLING attempt ',attempt,' ',format(Sys.time(),'%H:%M:%S'))
  started <- Sys.time()
  fit <- sampling(sm,data=dat,chains=8L,cores=8L,iter=iter,warmup=warmup,seed=seed,
    init=initial,pars=c('b','mu_b','sigma_b','sigma_y','tau','county_u','county_z','b_unit','U','theta','delta_U'),
    save_warmup=FALSE,control=ctl,refresh=1000L)
  dg <- diagnostics(fit,ctl$max_treedepth)
  result <- list(fit=fit,data=dat,variant='landscape_specific_AIG',diagnostics=dg,seed=seed,
    control=ctl,iterations=iter,warmup=warmup,chains=8L,
    elapsed_seconds=as.numeric(difftime(Sys.time(),started,units='secs')),attempt=attempt)
  saveRDS(result,file.path(root,'fits',paste0('landscape_targets_attempt_',attempt,'.rds')))
  write.csv(dg$summary,file.path(root,'results',paste0('diagnostics_attempt_',attempt,'.csv')),row.names=FALSE)
  write.csv(dg$parameters,file.path(root,'results',paste0('parameter_diagnostics_attempt_',attempt,'.csv')),row.names=FALSE)
  print(dg$summary)
  if(dg$summary$pass) { saveRDS(result,done); break }
}
if(!dg$summary$pass) stop('Diagnostic criteria not met; fit retained for inspection.')
stopifnot(identical(hashes,tools::md5sum(protected)))
capture.output(sessionInfo(),file=file.path(root,'results/sessionInfo.txt'))
message('MODEL COMPLETE ',format(Sys.time(),'%H:%M:%S'))
