suppressPackageStartupMessages(library(rstan))
suppressPackageStartupMessages(library(posterior))
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L)
root <- normalizePath(args[1])
source_path <- file.path(root, 'inputs/q33_setup.rds')
s <- readRDS(source_path)
original_data <- s$data
dat <- original_data
zero <- which(dat$reference_scale == 0, arr.ind = TRUE)
stopifnot(identical(unname(zero), matrix(c(2L, 10L), 1L, 2L)),
          s$base_setup$codes[10] == 'K', dat$inverse[10] == 0L)
ref <- read.csv(file.path(root, 'inputs/q33_intact_reference.csv'))
one <- ref[ref$landscape == 'low' & ref$attribute == 'K', ]
stopifnot(nrow(one) == 1L, one$n == 3L, one$raw_mean == 16,
          one$raw_sd == 0, one$reference_scale == 0,
          abs(one$raw_mean / one$common_raw_mean - dat$reference_location[2,10]) < 1e-14)
dat$F <- as.integer(dat$G * dat$J - 1L)
dat$free_index <- matrix(0L, dat$G, dat$J)
dat$fixed_U <- matrix(0, dat$G, dat$J)
mapping <- list()
k <- 0L
for (g in seq_len(dat$G)) for (j in seq_len(dat$J)) {
  fixed <- dat$reference_scale[g,j] == 0
  if (fixed) dat$fixed_U[g,j] <- 100 * dat$reference_location[g,j]
  else {
    k <- k + 1L
    dat$free_index[g,j] <- k
  }
  mapping[[length(mapping) + 1L]] <- data.frame(
    landscape=c('high','low')[g], attribute=s$base_setup$codes[j],
    group_index=g, attribute_index=j, free_index=dat$free_index[g,j],
    fixed=fixed, fixed_U=if (fixed) dat$fixed_U[g,j] else NA_real_,
    reference_location=dat$reference_location[g,j],
    reference_scale=dat$reference_scale[g,j], reference_df=dat$reference_df[g])
}
stopifnot(k == 31L, identical(sort(dat$free_index[dat$free_index > 0]), 1:31),
          dat$fixed_U[2,10] > dat$c[2,10],
          identical(dat[names(original_data)], original_data))
dir.create(file.path(root,'results'),showWarnings=FALSE)
dir.create(file.path(root,'fits'),showWarnings=FALSE)
write.csv(do.call(rbind,mapping),file.path(root,'results/q33_target_parameter_mapping.csv'),row.names=FALSE)
saveRDS(list(data=dat,original_data=original_data,fixed_target=one),
        file.path(root,'inputs/q33_fixed_target_stan_data.rds'))
protected <- c(source_path,file.path(root,'inputs/q33_intact_reference.csv'))
hashes <- tools::md5sum(protected)

diagnose <- function(fit, depth) {
  draws <- posterior::as_draws_array(as.array(fit))
  fixed_names <- c('U[2,10]','theta[2,10]')
  stopifnot(all(fixed_names %in% posterior::variables(draws)))
  fixed_draws <- as.matrix(fit,pars=c('U','theta'))[,fixed_names,drop=FALSE]
  stopifnot(all(fixed_draws[,'U[2,10]'] == dat$fixed_U[2,10]),
            all(fixed_draws[,'theta[2,10]'] == dat$reference_location[2,10]))
  varying <- posterior::subset_draws(draws,variable=setdiff(posterior::variables(draws),fixed_names))
  det <- posterior::summarise_draws(varying)
  sp <- get_sampler_params(fit,inc_warmup=FALSE)
  eb <- vapply(sp,function(z)mean(diff(z[,'energy__'])^2)/var(z[,'energy__']),numeric(1))
  d <- data.frame(max_rhat=max(det$rhat,na.rm=TRUE),
    min_ess_bulk=min(det$ess_bulk,na.rm=TRUE), min_ess_tail=min(det$ess_tail,na.rm=TRUE),
    divergences=sum(vapply(sp,function(z)sum(z[,'divergent__']),numeric(1))),
    depth_hits=sum(vapply(sp,function(z)sum(z[,'treedepth__']>=depth),numeric(1))),
    min_ebfmi=min(eb),nonfinite=sum(!is.finite(as.matrix(det[,c('rhat','ess_bulk','ess_tail')]))))
  d$pass <- with(d,nonfinite==0 & max_rhat<1.01 & min_ess_bulk>400 & min_ess_tail>400 &
                  divergences==0 & depth_hits==0 & min_ebfmi>.3)
  list(summary=d,parameters=det,ebfmi=eb,fixed_outputs_excluded=fixed_names)
}
initial <- function(chain_id=1L) {
  u <- 100*dat$reference_location
  u[,as.logical(dat$inverse)] <- 100/dat$reference_location[,as.logical(dat$inverse)]
  delta <- numeric(dat$F)
  for(g in 1:dat$G) for(j in 1:dat$J) if(dat$free_index[g,j]>0)
    delta[dat$free_index[g,j]] <- max(u[g,j]-dat$c[g,j],5)*exp(seq(-.03,.03,length.out=8)[chain_id])
  list(b_unit=matrix(.5,dat$G,dat$J),mu_b=c(.05,.01),sigma_b=c(.01,.003),
       sigma_y=matrix(15,dat$G,dat$J),tau=.1,county_z=rep(0,dat$K),delta_U_free=delta)
}
rstan_options(auto_write=FALSE)
message('Compiling q33 model: ',format(Sys.time(),'%H:%M:%S'))
st <- file.path(root,'code/q33_zero_scale_target.stan')
model <- stan_model(file=st,model_name='q33_single_fixed_target')
message('Mapping validated: exactly 31 free targets; low-cover SCC fixed at ',dat$fixed_U[2,10])
for(attempt in 1:2) {
  iter <- if(attempt==1)10000L else 20000L
  ctl <- list(adapt_delta=if(attempt==1).995 else .999,
              max_treedepth=if(attempt==1)15L else 18L)
  seed <- 2026110940L+attempt
  t0 <- Sys.time()
  message('FITTING q33 attempt ',attempt,': ',format(t0,'%H:%M:%S'))
  fit <- sampling(model,data=dat,chains=8,cores=4,iter=iter,warmup=iter/2,seed=seed,
    init=initial,pars=c('b','mu_b','sigma_b','sigma_y','tau','county_u','county_z',
                      'b_unit','U','theta','delta_U_free'),
    save_warmup=FALSE,control=ctl,refresh=0)
  dg <- diagnose(fit,ctl$max_treedepth)
  ans <- list(fit=fit,data=original_data,U=NULL,variant='q33',diagnostics=dg,
    seed=seed,control=ctl,iterations=iter,warmup=iter/2,chains=8,attempt=attempt,
    elapsed_seconds=as.numeric(difftime(Sys.time(),t0,units='secs')),
    stan_data=dat,fixed_target=one,stan_source=st,
    source_md5=hashes)
  saveRDS(ans,file.path(root,'fits',paste0('q33_attempt_',attempt,'.rds')))
  write.csv(dg$summary,file.path(root,'results/q33_diagnostics.csv'),row.names=FALSE)
  print(dg$summary)
  stopifnot(identical(tools::md5sum(protected),hashes))
  if(dg$summary$pass) {
    saveRDS(ans,file.path(root,'fits/q33.rds'))
    message('COMPLETED q33: ',format(Sys.time(),'%H:%M:%S'))
    break
  }
}
if(!dg$summary$pass)stop('q33 diagnostic gate failed after two attempts')
capture.output(sessionInfo(),file=file.path(root,'results/q33_sessionInfo.txt'))
