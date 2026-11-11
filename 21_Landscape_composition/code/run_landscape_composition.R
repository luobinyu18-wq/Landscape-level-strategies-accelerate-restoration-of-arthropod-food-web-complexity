args <- commandArgs(TRUE)
root <- if(length(args))normalizePath(args[1],mustWork=TRUE) else normalizePath(".",mustWork=TRUE)
stopifnot(basename(root)=="21_Landscape_composition")
shared <- file.path(dirname(root),"01_Primary_recovery/code")
for(spec in list(c("prepare_covariate_targets.R",dirname(root)),c("run_covariate_models.R",dirname(root),"21_Landscape_composition"))) {
  status <- system2(file.path(R.home("bin"),"Rscript"),c(shQuote(file.path(shared,spec[1])),shQuote(spec[-1])))
  if(status!=0L)stop("Covariate recovery script failed: ",spec[1])
}
