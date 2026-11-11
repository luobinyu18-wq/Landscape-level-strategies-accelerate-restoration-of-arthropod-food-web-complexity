#!/usr/bin/env Rscript


suppressPackageStartupMessages({library(igraph);library(vegan)})
arg<-commandArgs(FALSE)[grepl('^--file=',commandArgs(FALSE))][1]
script<-gsub('~+~',' ',sub('^--file=','',arg),fixed=TRUE)
root<-normalizePath(file.path(dirname(script),'..'))
latest<-dirname(root);old<-file.path(latest,'16_Network_covariates_null')
original<-file.path(latest,'13_Robustness')
for(folder in c('inputs/null_matrices','results/diagnostics','results','figures'))
  dir.create(file.path(root,folder),recursive=TRUE,showWarnings=FALSE)
source(file.path(original,'code/common.R'))
fp<-input_fingerprints(original)
fp16<-read.csv(file.path(old,'inputs/runtime_metadata/null_input_fingerprints.csv'))
for(field in c('matrix_md5','biomass_md5'))stopifnot(
  identical(fp[[field]],fp16[[field]][match(fp$plot_id,fp16$plot_id)]))
saved<-readRDS(file.path(old,'results/null_formal_networks.rds'))
stopifnot(saved$draws==999,saved$phase=='formal',saved$mask=='broad_traits')



env<-new.env(parent=globalenv())
env$input_root<-file.path(original,'inputs/archived_simulation')
env$trait<-read.csv(file.path(latest,'09_Food_web_resolution/inputs/plot_guild_inputs.csv'),
  check.names=FALSE,stringsAsFactors=FALSE)
env$traits_needed<-c('Fa','above','epi','hemi','eu')
functions_needed<-c('is_basal','read_plot','network_metrics','randomize_network')
for(ex in parse(file.path(old,'code/network_null.R')))
  if(is.call(ex) && identical(ex[[1]],as.name('<-')) && is.symbol(ex[[2]]) &&
     as.character(ex[[2]]) %in% functions_needed)eval(ex,envir=env)
stopifnot(all(vapply(functions_needed,function(x)is.function(env[[x]]),logical(1))))
obs<-read.csv(file.path(old,'results/network_metrics.csv'))
null<-read.csv(file.path(old,'results/null_formal_draws.csv'))
cov<-read.csv(file.path(old,'inputs/plot_covariates.csv'))
ids<-paste0('AG-',1:50)
co<-cov[match(ids,cov$plot_id),]
stopifnot(nrow(co)==50,!anyNA(co$age),!anyNA(co$cover_percent),length(unique(co$county))==6)
write.csv(co,file.path(root,'inputs/plot_covariates.csv'),row.names=FALSE)
metrics<-c('undirected_modularity','NODF','SCC_proportion')
out_names<-c('modularity','NODF','SCC_fraction')
o<-obs[match(ids,obs$plot_id),c('plot_id',metrics)]
names(o)[-1]<-out_names
n<-null[null$plot_id %in% ids,c('plot_id','iteration',metrics)]
names(n)[-(1:2)]<-out_names
stopifnot(nrow(n)==49950,!anyDuplicated(paste(n$plot_id,n$iteration)))
write.csv(o,file.path(root,'inputs/observed_metrics.csv'),row.names=FALSE)
write.csv(n,file.path(root,'inputs/null_metrics.csv'),row.names=FALSE)

checks<-list();files<-list()
for(index in seq_along(ids)) {
  id<-ids[index];p<-env$read_plot(id);old_auc<-load_plot(original,id)
  stopifnot(identical(p$w,saved$observed_matrices[[id]]),
    identical(unname(p$original_rectangular),unname(old_auc$matrix)),
    identical(unname(p$biomass),unname(old_auc$biomass)))
  p$allowed<-saved$allowed_masks[[id]]
  stopifnot(identical(p$broad,p$allowed))
  set.seed(saved$seed+index*100003L)
  nulls<-vector('list',999)
  metric_error<-0;weight_error<-0
  for(k in 1:999) {
    w<-env$randomize_network(p)
    stopifnot(all(diag(w)==diag(p$w)),all(w[p$basal,]==p$w[p$basal,]),
      sum(w>0)==sum(p$w>0))
    weight_error<-max(weight_error,abs(colSums(w)-colSums(p$w)))
    if(k<=3)stopifnot(identical(w,saved$representative_null_matrices[[id]][[k]]))
    if(k %in% c(1,2,3,499,999)) {
      mm<-env$network_metrics(w,p$consumers,p$biomass)
      ref<-null[null$plot_id==id & null$iteration==k,metrics]
      stopifnot(nrow(ref)==1)
      metric_error<-max(metric_error,abs(unlist(ref)-mm[metrics]))
    }
    rect<-w[,colnames(p$original_rectangular),drop=FALSE]
    colnames(rect)<-colnames(old_auc$matrix)
    stopifnot(identical(dim(rect),dim(old_auc$matrix)),
      identical(rownames(rect),rownames(old_auc$matrix)))
    nulls[[k]]<-rect
  }
  stopifnot(metric_error<1e-9,weight_error<1e-12)
  path<-file.path(root,'inputs/null_matrices',paste0(id,'.rds'))
  saveRDS(list(plot_id=id,original=old_auc$matrix,nulls=nulls,biomass=old_auc$biomass,
    null_seed=saved$seed+index*100003L,null_draws=999,
    matrix_md5=fp$matrix_md5[match(id,fp$plot_id)],
    biomass_md5=fp$biomass_md5[match(id,fp$plot_id)]),path,compress=TRUE)
  checks[[id]]<-data.frame(plot_id=id,null_draws=999,
    rows=nrow(old_auc$matrix),columns=ncol(old_auc$matrix),
    exact_first_three=TRUE,max_metric_error=metric_error,max_column_weight_error=weight_error)
  files[[id]]<-data.frame(plot_id=id,file=paste0('inputs/null_matrices/',id,'.rds'),
    md5=unname(tools::md5sum(path)))
  cat('Prepared',id,'\n')
}
write.csv(do.call(rbind,checks),file.path(root,'results/diagnostics/null_replay_checks.csv'),row.names=FALSE)
write.csv(do.call(rbind,files),file.path(root,'results/diagnostics/null_matrix_fingerprints.csv'),row.names=FALSE)
write.csv(fp,file.path(root,'results/diagnostics/source_fingerprints.csv'),row.names=FALSE)
inputs<-c(file.path(old,c('code/network_null.R','results/null_formal_draws.csv',
  'results/null_formal_networks.rds','results/network_metrics.csv','inputs/plot_covariates.csv')),
  file.path(latest,'09_Food_web_resolution/inputs/plot_guild_inputs.csv'))
write.csv(data.frame(file=inputs,md5=unname(tools::md5sum(inputs))),
  file.path(root,'results/diagnostics/preparation_source_fingerprints.csv'),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(root,'results/diagnostics/preparation_session_info.txt'))
cat('Prepared all 49,950 matched null networks without changing sources.\n')
