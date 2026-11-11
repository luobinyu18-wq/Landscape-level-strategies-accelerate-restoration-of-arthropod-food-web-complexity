#!/usr/bin/env Rscript

arg<-commandArgs(FALSE)[grepl('^--file=',commandArgs(FALSE))][1]
script<-gsub('~+~',' ',sub('^--file=','',arg),fixed=TRUE)
root<-normalizePath(file.path(dirname(script),'..'))
a<-read.csv(file.path(root,'results/auc/plot_null_auc.csv'))
ids<-paste0('AG-',1:50)
scenarios<-c('fixed_rewiring','fixed_extinction')
stopifnot(nrow(a)==100000L,setequal(a$plot_id,ids),setequal(a$draw_id,0:999),
  setequal(a$scenario,scenarios),!anyDuplicated(paste(a$plot_id,a$draw_id,a$scenario)),
  all(a$nsim==1000L),all(is.finite(a$auc)),all(a$auc>=0 & a$auc<=1),
  max(abs(a$auc-(a$first_half_mean+a$second_half_mean)/2))<1e-12)
obs<-read.csv(file.path(root,'inputs/observed_metrics.csv'))
nul<-read.csv(file.path(root,'inputs/null_metrics.csv'))
stopifnot(nrow(obs)==50,nrow(nul)==49950,setequal(obs$plot_id,ids))
old_names<-c('modularity','NODF','SCC_fraction')
before<-list(obs=obs[,c('plot_id',old_names)],nul=nul[,c('plot_id','iteration',old_names)])
for(sc in scenarios) {
  x<-a[a$scenario==sc,]
  oi<-match(paste(obs$plot_id,0),paste(x$plot_id,x$draw_id))
  ni<-match(paste(nul$plot_id,nul$iteration),paste(x$plot_id,x$draw_id))
  stopifnot(!anyNA(oi),!anyNA(ni))
  name<-paste0('AUC_',sc)
  obs[[name]]<-x$auc[oi];nul[[name]]<-x$auc[ni]
}
stopifnot(identical(before$obs,obs[,c('plot_id',old_names)]),
  identical(before$nul,nul[,c('plot_id','iteration',old_names)]))
write.csv(obs,file.path(root,'inputs/observed_metrics.csv'),row.names=FALSE)
write.csv(nul,file.path(root,'inputs/null_metrics.csv'),row.names=FALSE)
write.csv(data.frame(check=c('50 observed plots','49950 separate null networks',
  'Original three structural columns unchanged','Both AUC scenarios matched by plot and iteration'),
  passed=TRUE),file.path(root,'results/diagnostics/auc_join_checks.csv'),row.names=FALSE)
cat('Added both AUC scenarios; structural metrics and plot order unchanged.\n')
