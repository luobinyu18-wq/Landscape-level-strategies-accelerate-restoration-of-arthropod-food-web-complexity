suppressPackageStartupMessages(library(rstan))
args<-commandArgs(TRUE);stopifnot(length(args)>=1)
root<-normalizePath(args[1]);pr<-file.path(root,'01_Primary_recovery')
s<-readRDS(file.path(pr,'inputs/setup.rds'));bs<-s$base_setup
base<-readRDS(file.path(pr,'fits/distributional_AIG.rds'))
q3<-function(z)as.numeric(quantile(z,c(.025,.5,.975)))
summarize<-function(f,key){
 stopifnot(f$diagnostics$summary$pass)
 dd<-as.matrix(f$fit);rs<-ct<-list();tt<-bb<-vector('list',2)
 for(g in 1:2){
  tt[[g]]<-bb[[g]]<-matrix(NA_real_,nrow(dd),16)
  for(j in 1:16){
   U<-if(is.null(f$U))dd[,sprintf('U[%d,%d]',g,j)] else rep(f$U[g,j],nrow(dd))
   b<-dd[,sprintf('b[%d,%d]',g,j)];c0<-f$data$c[g,j]
   time<-pmax(0,log((U-c0)/(.1*U))/b);p30<-100*(c0+(U-c0)*(-expm1(-30*b)))/U
   raw30<-c0+(U-c0)*(-expm1(-30*b));bb[[g]][,j]<-b;tt[[g]][,j]<-time
   vals<-list(lambda=b,T90=time,R30=p30,R30_raw_scale=raw30,initial_percent=100*c0/U)
   row<-data.frame(scenario=key,landscape=c('high','low')[g],attribute=bs$codes[j],label=bs$labels[j])
   for(nm in names(vals)){q<-q3(vals[[nm]]);for(k in 1:3)row[[paste0(nm,c('_lower','_median','_upper')[k])]]<-q[k]}
   row$probability_T90_zero<-mean(time==0);rs[[length(rs)+1]]<-row
  }
 }
 for(j in 1:16){
  row<-data.frame(scenario=key,attribute=bs$codes[j],label=bs$labels[j])
  for(nm in c('rate_ratio','T90_ratio')){
   z<-if(nm=='rate_ratio')bb[[1]][,j]/bb[[2]][,j] else tt[[2]][,j]/tt[[1]][,j]
   if(nm=='rate_ratio')stopifnot(all(is.finite(z)))
   
   
   
   
   row[[paste0(nm,'_undefined_draws')]]<-sum(is.nan(z))
   row[[paste0(nm,'_infinite_draws')]]<-sum(is.infinite(z))
   q<-if(all(is.nan(z)))rep(NA_real_,3) else q3(z[!is.nan(z)])
   for(k in 1:3)row[[paste0(nm,c('_lower','_median','_upper')[k])]]<-q[k]
  }
  row$probability_high_rate_faster<-mean(bb[[1]][,j]>bb[[2]][,j]);row$probability_high_T90_shorter<-mean(tt[[1]][,j]<tt[[2]][,j]);ct[[j]]<-row
 }
 list(summary=do.call(rbind,rs),contrasts=do.call(rbind,ct),diagnostics=cbind(scenario=key,f$diagnostics$summary))
}
for(mod in if(length(args)>1L)args[-1] else c('02_Prior_sensitivity','04_Cover_thresholds','05_AIG_SD_sensitivity','12_Young_plot_exclusion')){
 keys<-switch(mod,'02_Prior_sensitivity'=c('baseline','broader_mu','broader_sigma','broader_both'),'04_Cover_thresholds'=c('baseline','q33','q50','q67'),'05_AIG_SD_sensitivity'=c('minus_SD','mean','plus_SD'),'12_Young_plot_exclusion'=c('full_data','exclude_years_1_to_5'))
 paths<-setNames(file.path(root,mod,'fits',paste0(keys,'.rds')),keys)
 paths[keys%in%c('baseline','full_data')]<-file.path(pr,'fits/distributional_AIG.rds')
 if(!all(file.exists(paths))){message('NOT READY ',mod);next}
 zz<-lapply(keys,function(k)summarize(readRDS(paths[k]),k));out<-file.path(root,mod,'results')
 dir.create(out,recursive=TRUE,showWarnings=FALSE)
 su<-do.call(rbind,lapply(zz,`[[`,'summary'));ct<-do.call(rbind,lapply(zz,`[[`,'contrasts'));dg<-do.call(rbind,lapply(zz,`[[`,'diagnostics'))
 refkey<-if(mod=='05_AIG_SD_sensitivity')'mean' else keys[1]
 b<-su[su$scenario==refkey,];idx<-match(paste(su$landscape,su$attribute),paste(b$landscape,b$attribute))
 su$T90_median_change_percent<-100*(su$T90_median/b$T90_median[idx]-1)
 su$lambda_median_change_percent<-100*(su$lambda_median/b$lambda_median[idx]-1)
 su$R30_change_pp<-su$R30_median-b$R30_median[idx]
 su$T90_CrI_width_ratio_to_primary<-(su$T90_upper-su$T90_lower)/(b$T90_upper[idx]-b$T90_lower[idx])
 if(mod=='02_Prior_sensitivity'){
  names(su)[1]<-'variant';names(ct)[1]<-'variant';names(dg)[1]<-'variant'
  write.csv(su,file.path(out,'prior_posterior_summary.csv'),row.names=FALSE)
  write.csv(ct,file.path(out,'prior_landscape_contrasts.csv'),row.names=FALSE)
 }
 if(mod=='12_Young_plot_exclusion'){names(su)[1]<-'model';names(ct)[1]<-'model';names(dg)[1]<-'model'}
 write.csv(su,file.path(out,'recovery_summary.csv'),row.names=FALSE)
 write.csv(ct,file.path(out,'landscape_contrasts.csv'),row.names=FALSE)
 write.csv(dg,file.path(out,'sampling_diagnostics.csv'),row.names=FALSE)
 if(mod=='05_AIG_SD_sensitivity'){
  hi<-su[su$landscape=='high',];lo<-su[su$landscape=='low',]
  envelope<-do.call(rbind,lapply(bs$codes,function(a){h<-hi[hi$attribute==a,];l<-lo[lo$attribute==a,];data.frame(attribute=a,label=h$label[1],max_high_median=max(h$T90_median),min_low_median=min(l$T90_median),all_high_faster=max(h$T90_median)<min(l$T90_median))}))
  write.csv(envelope,file.path(out,'cross_scenario_envelope.csv'),row.names=FALSE)
 }
 message('SUMMARIZED ',mod)
}
