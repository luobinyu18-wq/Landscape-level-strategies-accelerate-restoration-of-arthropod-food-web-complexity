#!/usr/bin/env Rscript

full<-commandArgs(trailingOnly=FALSE)
script<-gsub('~+~',' ',sub('^--file=','',full[grepl('^--file=',full)][1]),fixed=TRUE)
engine<-file.path(dirname(normalizePath(script,mustWork=TRUE)),'fit_slope_models.R')
status<-system2(file.path(R.home('bin'),'Rscript'),
  c(shQuote(engine),'--auc-precision',vapply(commandArgs(trailingOnly=TRUE),shQuote,character(1))))
quit(save='no',status=status)
