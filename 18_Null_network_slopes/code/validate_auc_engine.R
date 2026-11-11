#!/usr/bin/env Rscript
full <- commandArgs(FALSE)
script <- gsub("~+~", " ", sub("^--file=", "", full[grepl("^--file=", full)][1]), fixed=TRUE)
root <- normalizePath(file.path(dirname(script), ".."), mustWork=TRUE)
latest <- dirname(root)
src <- file.path(latest, "13_Robustness")
source(file.path(src, "code", "common.R"))
Rcpp::sourceCpp(file.path(root, "code", "auc_engine.cpp"))
original_fun <- load_robustness_function(src)
grid <- parameter_grid()
args <- commandArgs(TRUE)
workers <- as.integer(option_value(args, "workers", "6"))
stopifnot(workers >= 1L, workers <= 32L)
vdir <- file.path(root, "results/diagnostics")
dir.create(vdir, recursive=TRUE, showWarnings=FALSE)
runtime_dir <- file.path(root, "inputs/runtime_metadata")
dir.create(runtime_dir, recursive=TRUE, showWarnings=FALSE)
ids <- paste0("AG-", 1:50)
parallel_map <- function(x, fun) if(workers > 1L && .Platform$OS.type != "windows")
  parallel::mclapply(x, fun, mc.cores=workers, mc.preschedule=FALSE, mc.set.seed=FALSE) else lapply(x, fun)
check_pair <- function(matrix, biomass, label, nsim=10L) {
  out <- lapply(seq_len(nrow(grid)), function(j) {
    sd <- 420010L + j
    set.seed(sd, kind="Mersenne-Twister", normal.kind="Inversion", sample.kind="Rejection")
    a <- replicate(nsim, original_fun(matrix, biomass, grid$rewiring_prob[j], grid$extinction_threshold[j], TRUE))
    arng <- .Random.seed
    set.seed(sd, kind="Mersenne-Twister", normal.kind="Inversion", sample.kind="Rejection")
    b <- original_auc_draws_cpp(matrix, biomass, grid$rewiring_prob[j], grid$extinction_threshold[j], nsim)
    same <- identical(a,b); same_rng <- identical(arng,.Random.seed)
    if(!same || !same_rng) stop("Exact-engine parity failed: ",label," setting ",j)
    data.frame(input=label,setting=j,scenario=grid$scenario[j],parameter=grid$parameter[j],
      nsim=nsim,bitwise_auc=same,identical_final_rng=same_rng,max_error=max(abs(a-b)))
  })
  do.call(rbind,out)
}
started <- proc.time()[["elapsed"]]
original_checks <- parallel_map(ids, function(id) {
  x <- load_plot(src,id)
  check_pair(x$matrix,x$biomass,id)
})
if(any(vapply(original_checks,inherits,logical(1),what="try-error"))) stop("Original validation worker failed.")
sizes <- vapply(ids,function(id)nrow(readRDS(file.path(root,"inputs/null_matrices",paste0(id,".rds")))$original),integer(1))
pilot_ids <- ids[order(sizes)][unique(round(seq(1,50,length.out=10)))]
if(!"AG-9" %in% pilot_ids) pilot_ids[5] <- "AG-9"
pilot_ids <- unique(pilot_ids)
null_checks <- parallel_map(pilot_ids,function(id) {
  x <- readRDS(file.path(root,"inputs/null_matrices",paste0(id,".rds")))
  do.call(rbind,lapply(c(1L,999L),function(k)check_pair(x$nulls[[k]],x$biomass,paste0(id,"_null",k))))
})
if(any(vapply(null_checks,inherits,logical(1),what="try-error"))) stop("Null validation worker failed.")
toy <- matrix(c(0,0,1,.1,.2, 0,.5,0,0,.5, .5,.5,0,0,0),5,3,
  dimnames=list(c("basal","A","B","C","D"),c("A","B","C")))
toy_checks <- rbind(check_pair(toy,c(0,1,1,1,1),"tied_biomass_thresholds",50L),
  check_pair(toy,rep(0,5),"zero_biomass",50L),
  check_pair(toy * (1 + .Machine$double.eps),c(1,3,2,1,4),"near_threshold_roundoff",50L))
checks <- rbind(do.call(rbind,original_checks),do.call(rbind,null_checks),toy_checks)
write.csv(checks,file.path(runtime_dir,"auc_engine_parity.csv"),row.names=FALSE)
cat("Parity passed:",nrow(checks),"matrix/setting tests; every draw and final RNG state identical.\n")
cat("Parity elapsed:",proc.time()[["elapsed"]]-started,"seconds.\n")
fingerprints <- c(file.path(root,"code/auc_engine.cpp"),file.path(src,"code/calculate_robustness.R"))
write.csv(data.frame(file=basename(fingerprints),md5=unname(tools::md5sum(fingerprints))),
  file.path(runtime_dir,"auc_engine_fingerprints.csv"),row.names=FALSE)
if(!"--pilot" %in% args) quit(save="no")



pilot_draws <- unique(round(seq(1,999,length.out=20)))
pilot_start <- proc.time()[["elapsed"]]
precision <- parallel_map(pilot_ids,function(id) {
  x <- readRDS(file.path(root,"inputs/null_matrices",paste0(id,".rds")))
  i <- match(id,ids)
  rows <- list()
  for(k in pilot_draws) {
    settings <- lapply(seq_len(nrow(grid)),function(j) {
      seed <- 20260924L+i*1000000L+k*100L+j
      set.seed(seed,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
      a <- original_auc_draws_cpp(x$nulls[[k]],x$biomass,grid$rewiring_prob[j],grid$extinction_threshold[j],1000L)
      do.call(rbind,lapply(c(100L,200L,500L,1000L),function(n) data.frame(
        scenario=grid$scenario[j],nsim=n,mean=mean(a[seq_len(n)]),variance_mean=var(a[seq_len(n)])/n)))
    })
    st <- do.call(rbind,settings)
    for(sc in unique(grid$scenario)) for(n in c(100L,200L,500L,1000L)) {
      ss <- st[st$scenario==sc & st$nsim==n,]
      rows[[length(rows)+1L]] <- data.frame(plot_id=id,draw_id=k,scenario=sc,nsim=n,
        auc=mean(ss$mean),mcse=sqrt(sum(ss$variance_mean))/nrow(ss))
    }
  }
  cat("Precision pilot",id,"complete.\n");flush.console()
  do.call(rbind,rows)
})
if(any(vapply(precision,inherits,logical(1),what="try-error"))) stop("Precision worker failed.")
pd <- do.call(rbind,precision)
write.csv(pd,file.path(vdir,"auc_precision_pilot.csv"),row.names=FALSE)
comparison <- list()
for(id in pilot_ids) for(sc in unique(grid$scenario)) {
  d <- pd[pd$plot_id==id & pd$scenario==sc,]
  reference <- d[d$nsim==1000L,]
  between_sd <- sqrt(max(0,var(reference$auc)-mean(reference$mcse^2)))
  for(n in c(100L,200L,500L,1000L)) {
    q <- d[d$nsim==n,]
    err <- q$auc-reference$auc[match(q$draw_id,reference$draw_id)]
    rms_mcse <- sqrt(mean(q$mcse^2))
    comparison[[length(comparison)+1L]] <- data.frame(plot_id=id,scenario=sc,nsim=n,
      n_nulls=nrow(q),null_sd_1000=sd(reference$auc),null_between_sd_debiased=between_sd,
      rms_mcse=rms_mcse,mcse_to_between_sd=if(between_sd>0)rms_mcse/between_sd else NA_real_,
      rmse_vs_1000=sqrt(mean(err^2)),mean_error_vs_1000=mean(err),
      max_absolute_error_vs_1000=max(abs(err)),correlation_vs_1000=cor(q$auc,reference$auc))
  }
}
pc <- do.call(rbind,comparison)
write.csv(pc,file.path(vdir,"auc_precision_comparison.csv"),row.names=FALSE)
write.csv(data.frame(plots=length(pilot_ids),nulls_per_plot=length(pilot_draws),settings=25L,
  inner_repetitions=1000L,total_simulations=length(pilot_ids)*length(pilot_draws)*25L*1000L,
  workers=workers,elapsed_seconds=proc.time()[["elapsed"]]-pilot_start),
  file.path(vdir,"auc_pilot_timing.csv"),row.names=FALSE)
print(aggregate(cbind(mcse_to_between_sd,rmse_vs_1000,correlation_vs_1000)~nsim,pc,median))
capture.output(sessionInfo(),file=file.path(vdir,"auc_engine_session_info.txt"))
