script_arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
stopifnot(length(script_arg)==1L)
root <- dirname(normalizePath(gsub("~+~"," ",sub("^--file=","",script_arg),fixed=TRUE),mustWork=TRUE))
args <- commandArgs(TRUE)
mode <- if(length(args))args[1] else "--validate"
stopifnot(length(args)<=1L,mode %in% c("--validate","--refit","--summarize","--figures"))
run <- function(name,...) {
  status <- system2(file.path(R.home("bin"),"Rscript"),c(shQuote(file.path(root,"code",name)),shQuote(c(...))))
  if(status!=0L)stop("Script failed: ",name)
}
if(mode %in% c("--validate","--refit")) {
  source(file.path(root,"code/prepare_inputs.R"));prepare_recovery_inputs(root)
  message("Recovery inputs verified.")
}
if(mode=="--refit") run("run_distributional_aig.R",root)
if(mode %in% c("--refit","--summarize")) {
  run("summarize_distributional_aig.R",root)
  run("primary_diagnostic_facts.R",root)
}
if(mode %in% c("--refit","--summarize","--figures")) {
  run("export_primary_figures.R",root)
  run("export_figure3_with_observations.R",root,root)
}
