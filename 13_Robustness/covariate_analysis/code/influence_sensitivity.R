#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(sandwich))
sa<-commandArgs(FALSE)[grepl('^--file=',commandArgs(FALSE))][1]
script<-gsub('~+~',' ',sub('^--file=','',sa),fixed=TRUE)
root<-normalizePath(file.path(dirname(script),'..'))
fits<-readRDS(file.path(root,'results','robustness_models.rds'))
data_by_fit<-readRDS(file.path(root,'results','model_data_by_fit.rds'))
out<-list()
for(key in names(fits)) {
  parts<-strsplit(key,'__',fixed=TRUE)[[1]]
  if(length(parts)!=5 || parts[5]!='fixed' ||
     !parts[3] %in% c('Community_connectance','Network_abundance_connectance'))next
  fit<-fits[[key]];d<-data_by_fit[[key]]
  stopifnot(inherits(fit,'lm'),nrow(d)==50,!anyDuplicated(d$plot_id))
  focal<-if(parts[2]=='architecture')'structure_z' else c('cover_z','age_z:cover_z')
  for(i in seq_len(nrow(d))) {
    reduced<-lm(formula(fit),data=d[-i,,drop=FALSE])
    b<-coef(reduced);V<-sandwich::vcovHC(reduced,type='HC3');df<-df.residual(reduced)
    stopifnot(all(is.finite(b)),all(is.finite(V)))
    q<-b[focal];Fv<-drop(t(q)%*%solve(V[focal,focal,drop=FALSE],q))/length(q)
    pv<-pf(Fv,length(q),df,lower.tail=FALSE)
    for(term in focal)out[[length(out)+1]]<-data.frame(scenario=parts[1],analysis=parts[2],
      model=parts[3],focal=parts[4],omitted_plot=d$plot_id[i],term,
      estimate=b[term],conf_low=b[term]-qt(.975,df)*sqrt(V[term,term]),
      conf_high=b[term]+qt(.975,df)*sqrt(V[term,term]),
      full_estimate=coef(fit)[term],joint_F=Fv,joint_df1=length(q),joint_df2=df,
      joint_p_HC3=pv,n=nrow(d)-1,row.names=NULL)
  }
}
result<-do.call(rbind,out)
stopifnot(nrow(result)>0,all(result$n==49))
write.csv(result,file.path(root,'results/diagnostics','leave_one_plot_out.csv'),row.names=FALSE)
cat('Saved',nrow(result),'leave-one-plot-out coefficient rows.\n')
