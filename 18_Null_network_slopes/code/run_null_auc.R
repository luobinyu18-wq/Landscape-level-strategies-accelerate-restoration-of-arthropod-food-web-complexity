#!/usr/bin/env Rscript


full <- commandArgs(FALSE)
script <- gsub("~+~", " ", sub("^--file=", "", full[grepl("^--file=", full)][1]), fixed=TRUE)
root <- normalizePath(file.path(dirname(script), ".."), mustWork=TRUE)
latest <- dirname(root)
src <- file.path(latest,"13_Robustness")
source(file.path(src,"code/common.R"))
args <- commandArgs(TRUE)
if(any(!grepl("^--(resume|validate)$|^--(workers|inner|seed)=",args))) stop("Unknown options.")
workers <- as.integer(option_value(args,"workers","6"))
inner <- as.integer(option_value(args,"inner","1000"))
seed <- as.integer(option_value(args,"seed","20260924"))
stopifnot(workers>=1L,workers<=32L,inner>=2L,is.finite(inner),
  seed>=0L,seed<.Machine$integer.max-51000000L)
ids <- paste0("AG-",1:50)
grid <- parameter_grid()
input_paths <- file.path(root,"inputs/null_matrices",paste0(ids,".rds"))
stopifnot(all(file.exists(input_paths)))
input_md5 <- unname(tools::md5sum(input_paths))
source_fp <- input_fingerprints(src)
engine <- file.path(root,"code/auc_engine.cpp")
algorithm <- file.path(src,"code/calculate_robustness.R")
engine_md5 <- unname(tools::md5sum(engine))
algorithm_md5 <- unname(tools::md5sum(algorithm))
validation_fp <- read.csv(file.path(root,"inputs/runtime_metadata/auc_engine_fingerprints.csv"),stringsAsFactors=FALSE)
stopifnot(validation_fp$md5[validation_fp$file==basename(engine)]==engine_md5,
  validation_fp$md5[validation_fp$file==basename(algorithm)]==algorithm_md5)
parity <- read.csv(file.path(root,"inputs/runtime_metadata/auc_engine_parity.csv"))
stopifnot(nrow(parity)>1000L,all(parity$bitwise_auc),all(parity$identical_final_rng),all(parity$max_error==0))
Rcpp::sourceCpp(engine)
out <- file.path(root,"results/auc")
per_plot <- file.path(out,"per_plot")
dir.create(per_plot,recursive=TRUE,showWarnings=FALSE)
manifest <- data.frame(plot_id=ids,null_input_md5=input_md5,
  matrix_md5=source_fp$matrix_md5[match(ids,source_fp$plot_id)],
  biomass_md5=source_fp$biomass_md5[match(ids,source_fp$plot_id)],
  engine_md5=engine_md5,algorithm_md5=algorithm_md5,inner=inner,master_seed=seed)
write.csv(manifest,file.path(out,"input_manifest.csv"),row.names=FALSE)
write.csv(grid,file.path(out,"parameter_grid.csv"),row.names=FALSE)
writeLines(c("Random-removal AUC for 50 observed networks (draw_id = 0) and 999 constrained null networks per plot (draw_id = 1-999).",
  "Algorithm: resource-row removal, additive rewiring (+1), nonrecursive consumer-threshold counting and row-plus-column normalization.",
  "Fixed rewiring: 0.5; extinction thresholds: 0.10-0.75 by 0.05 (14 settings). Fixed extinction: 0.5; rewiring probabilities: 0-1 by 0.1 (11 settings).",
  "Scenario AUC is the arithmetic mean of per-setting AUC means.",
  paste("Inner random-removal simulations per setting:",inner),
  "Observed seed = 20260923 + AG_numeric_index * 100 + setting_index.",
  paste("Null seed =",seed,"+ AG_numeric_index * 1000000 + draw_id * 100 + setting_index."),
  "RNG: Mersenne-Twister / Inversion / Rejection, reset per network-setting.",
  "MCSE = sqrt(sum(setting_sd^2 / inner)) / number_of_settings.",
  paste("R:",R.version.string),paste("Rcpp:",as.character(packageVersion("Rcpp")))),file.path(out,"auc_methods.txt"))
if("--validate" %in% args) {
  cat("Validated engine/source fingerprints and",length(ids),"null-matrix input files. No simulations run.\n")
  quit(save="no")
}
resume <- "--resume" %in% args
run_plot <- function(i) {
  id <- ids[i]
  csv <- file.path(per_plot,paste0(id,"_auc.csv"))
  mp <- file.path(per_plot,paste0(id,"_manifest.rds"))
  expected <- as.list(manifest[i,])
  if(resume && file.exists(csv) && file.exists(mp)) {
    previous <- readRDS(mp)
    if(!identical(previous$inputs,expected) || !identical(previous$output_md5,unname(tools::md5sum(csv))))
      stop("Resume provenance mismatch: ",id)
    d <- read.csv(csv,stringsAsFactors=FALSE)
    stopifnot(nrow(d)==2000L,all(d$nsim==inner),setequal(d$draw_id,0:999),
      !anyDuplicated(paste(d$draw_id,d$scenario)))
    cat("Reused",id,"after fingerprint validation.\n");flush.console()
    return(d)
  }
  x <- readRDS(input_paths[i])
  current <- load_plot(src,id)
  stopifnot(identical(x$plot_id,id),length(x$nulls)==999L,x$null_draws==999,
    identical(x$original,current$matrix),identical(x$biomass,current$biomass),
    identical(x$matrix_md5,source_fp$matrix_md5[match(id,source_fp$plot_id)]),
    identical(x$biomass_md5,source_fp$biomass_md5[match(id,source_fp$plot_id)]))
  rows <- vector("list",1000L)
  parameter_rows <- vector("list",1000L)
  half <- floor(inner/2)
  for(k in 0:999) {
    matrix <- if(k==0L)x$original else x$nulls[[k]]
    stopifnot(identical(dim(matrix),dim(x$original)),identical(dimnames(matrix),dimnames(x$original)))
    st <- lapply(seq_len(nrow(grid)),function(j) {
      rng_seed <- if(k==0L)20260923L+i*100L+j else seed+i*1000000L+k*100L+j
      set.seed(rng_seed,kind="Mersenne-Twister",normal.kind="Inversion",sample.kind="Rejection")
      a <- original_auc_draws_cpp(matrix,x$biomass,grid$rewiring_prob[j],grid$extinction_threshold[j],inner)
      data.frame(draw_id=k,setting=j,scenario=grid$scenario[j],parameter=grid$parameter[j],
        mean=mean(a),variance_mean=var(a)/inner,
        first_half_mean=mean(a[seq_len(half)]),first_half_variance_mean=var(a[seq_len(half)])/half,
        second_half_mean=mean(a[(half+1L):inner]),second_half_variance_mean=var(a[(half+1L):inner])/(inner-half),
        seed=rng_seed)
    })
    settings <- do.call(rbind,st)
    parameter_rows[[k+1L]] <- settings
    rows[[k+1L]] <- do.call(rbind,lapply(unique(grid$scenario),function(sc) {
      z <- settings[settings$scenario==sc,]
      data.frame(plot_id=id,draw_id=k,scenario=sc,auc=mean(z$mean),
        mcse=sqrt(sum(z$variance_mean))/nrow(z),
        first_half_mean=mean(z$first_half_mean),first_half_mcse=sqrt(sum(z$first_half_variance_mean))/nrow(z),
        second_half_mean=mean(z$second_half_mean),second_half_mcse=sqrt(sum(z$second_half_variance_mean))/nrow(z),
        nsim=inner,n_settings=nrow(z))
    }))
    if(k %in% c(250L,500L,750L)) {cat(id,":",k,"/999 null networks\n");flush.console()}
  }
  d <- do.call(rbind,rows)
  stopifnot(nrow(d)==2000L,all(is.finite(d$auc)),all(d$auc>=0 & d$auc<=1),
    all(is.finite(d$mcse)),all(d$mcse>=0))
  settings_file <- file.path(per_plot,paste0(id,"_settings.rds"))
  saveRDS(do.call(rbind,parameter_rows),settings_file,compress=TRUE)
  write.csv(d,csv,row.names=FALSE)
  saveRDS(list(inputs=expected,output_md5=unname(tools::md5sum(csv)),
    settings_md5=unname(tools::md5sum(settings_file))),mp)
  cat("Completed",id,"1000 networks × 25 settings ×",inner,"removals.\n");flush.console()
  d
}
started <- proc.time()[["elapsed"]]
res <- if(workers>1L && .Platform$OS.type!="windows") parallel::mclapply(seq_along(ids),run_plot,
  mc.cores=workers,mc.preschedule=FALSE,mc.set.seed=FALSE) else lapply(seq_along(ids),run_plot)
if(any(vapply(res,inherits,logical(1),what="try-error"))) stop("A worker failed; completed plots can be resumed.")
combined <- do.call(rbind,res)
stopifnot(nrow(combined)==100000L,!anyDuplicated(paste(combined$plot_id,combined$draw_id,combined$scenario)))
write.csv(combined,file.path(out,"plot_null_auc.csv"),row.names=FALSE)
reference <- read.csv(file.path(latest,"13_Robustness/covariate_analysis/results/original_auc/plot_scenario_auc.csv"))
observed <- combined[combined$draw_id==0L,]
match_id <- match(paste(observed$plot_id,observed$scenario),paste(reference$plot_id,reference$scenario))
stopifnot(!anyNA(match_id))
error <- max(abs(observed$auc-reference$random_mean[match_id]))
if(inner==1000L) stopifnot(error<1e-12)
write.csv(data.frame(check="Observed draws match module17",inner=inner,max_absolute_error=error,
  same_inner_count=inner==1000L),file.path(root,"results/diagnostics/auc_observed_reference.csv"),row.names=FALSE)
write.csv(data.frame(plots=50L,networks_per_plot=1000L,null_networks_per_plot=999L,
  settings=25L,inner=inner,total_simulations=50*1000*25*inner,
  workers=workers,elapsed_seconds=proc.time()[["elapsed"]]-started),file.path(out,"timing.csv"),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(out,"session_info.txt"))
cat("Complete:",file.path(out,"plot_null_auc.csv"),"\n")
