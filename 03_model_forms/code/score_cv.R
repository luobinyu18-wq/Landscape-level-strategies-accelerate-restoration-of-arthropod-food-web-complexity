source(file.path(commandArgs(trailingOnly=TRUE)[1],"code/common.R"))
logmean<-function(z) {m<-max(z);m+log(mean(exp(z-m)))}
log_I<-function(n,S,s0=30) {
 stopifnot(all(is.finite(S)),all(S>0));p<-(1-n)/2;x<-sqrt(S)/s0
 ans<-.5*p*(log(S)+2*log(s0))+log(besselK(x,abs(p),expon.scaled=TRUE))-x
 stopifnot(all(is.finite(ans)));ans
}
valid<-list()
for(n in 16:24)for(S in c(30,3000,30000)) {
 f<-function(t)(1-n)*t-S*exp(-2*t)/2-exp(2*t)/(2*30^2)
 mode<-optimize(f,c(-10,10),maximum=TRUE)
 val<-mode$objective+log(integrate(function(t)exp(f(t)-mode$objective),-20,20,rel.tol=1e-11,subdivisions=1000)$value)
 valid[[length(valid)+1]]<-data.frame(n=n,S=S,analytic=log_I(n,S),quadrature=val)
}
valid<-do.call(rbind,valid);stopifnot(max(abs(valid$analytic-valid$quadrature))<1e-8)
all_scores<-all_dg<-precision<-list()
for(r in 1:2)for(f in 1:5)for(v in curves) {
 key<-paste0("cv_",v,"_r",r,"_f",f)
 fitpath<-file.path(root,"fits",paste0(key,".rds"))
 metapath<-file.path(root,"inputs",paste0(key,"_holdout.rds"))
 scorepath<-file.path(root,"results",paste0(key,"_held_out.csv"))
 dgpath<-file.path(root,"results",paste0(key,"_accepted_diagnostics.csv"))
 precpath<-file.path(root,"results",paste0(key,"_score_precision.csv"))
 if(!file.exists(fitpath) || !file.exists(metapath))next
 if(all(file.exists(c(scorepath,dgpath,precpath))) && "all_score_mcse"%in%names(read.csv(precpath))) {
  all_scores[[key]]<-read.csv(scorepath);all_dg[[key]]<-read.csv(dgpath)
  precision[[key]]<-read.csv(precpath)
  stopifnot(precision[[key]]$fit_md5==unname(tools::md5sum(fitpath)))
  next
 }
 x<-readRDS(file.path(root,"fits",paste0(key,".rds")))
 meta<-readRDS(file.path(root,"inputs",paste0(key,"_holdout.rds")))
 stopifnot(x$diagnostics$summary$pass,identical(x$data$y,bs$data$y[!bs$long$plot_id%in%meta$test_plot_ids]))
 dd<-as.matrix(x$fit);ar<-as.array(x$fit);ni<-dim(ar)[1];nc<-dim(ar)[2]
 tr<-x$data;te<-meta$test_data
 stopifnot(identical(x$stan_md5,stan_md5),
  identical(tr$reference_location,dat$reference_location),
  identical(tr$reference_scale,dat$reference_scale),identical(tr$reference_df,dat$reference_df),
  identical(te$reference_location,dat$reference_location),
  identical(te$reference_scale,dat$reference_scale),identical(te$reference_df,dat$reference_df))
 mu_tr<-mu_draws(dd,tr,v);mu_te<-mu_draws(dd,te,v)
 sig<-dd[,sprintf("sigma_y[%d,%d]",te$landscape,te$attribute),drop=FALSE]
 cell_tr<-tr$attribute+16*(tr$landscape-1)
 cell_te<-te$attribute+16*(te$landscape-1)
 sse<-sapply(1:32,function(j) {
  idx<-which(cell_tr==j);rowSums(sweep(mu_tr[,idx,drop=FALSE],2,tr$y[idx],"-")^2)
 })
 nn<-tabulate(cell_tr,32);ll<-matrix(NA_real_,nrow(dd),te$N)
 for(i in seq_len(te$N)) {
  j<-cell_te[i];err2<-(te$y[i]-mu_te[,i])^2
  ll[,i]<--.5*log(2*pi)+log_I(nn[j]+1,sse[,j]+err2)-log_I(nn[j],sse[,j])
 }
 naive<-matrix(dnorm(rep(te$y,each=nrow(dd)),as.vector(mu_te),as.vector(sig),log=TRUE),nrow=nrow(dd))
 set.seed(2026092400+r*100+f*10+match(v,curves))
 yrep<-mu_te+matrix(rnorm(length(mu_te),sd=as.vector(sig)),nrow=nrow(dd))
 qq<-apply(yrep,2,quantile,c(.025,.975))
 ans<-meta$test_rows;ans$curve<-v;ans$repeat_id<-r;ans$fold<-f
 ans$predicted_mean<-colMeans(mu_te);ans$log_predictive_density<-apply(ll,2,logmean)
 ans$naive_log_predictive_density<-apply(naive,2,logmean)
 ans$squared_error<-(ans$response-ans$predicted_mean)^2;ans$lower95<-qq[1,];ans$upper95<-qq[2,]
 ans$covered95<-ans$response>=ans$lower95 & ans$response<=ans$upper95;ans$interval_width<-ans$upper95-ans$lower95
 half<-floor(nrow(ll)/2)
 ans$half_draw_score_difference<-apply(ll[1:half,,drop=FALSE],2,logmean)-apply(ll[(half+1):nrow(ll),,drop=FALSE],2,logmean)
 ans$log_score_mcse<-vapply(seq_len(te$N),function(i) {
  w<-matrix(exp(ll[,i]-max(ll[,i])),ni,nc)
  as.numeric(posterior::mcse_mean(w))/mean(w)
 },numeric(1))
 density_influence<-apply(ll,2,function(z) {
  w<-exp(z-max(z));w/mean(w)-1
 })
 aggregate_score_mcse<-function(idx)as.numeric(posterior::mcse_mean(
  matrix(rowSums(density_influence[,idx,drop=FALSE]),ni,nc)))
 ans$label<-bs$labels[ans$attribute_index]
 stopifnot(all(is.finite(ans$log_score_mcse)),all(is.finite(ans$log_predictive_density)))
 all_scores[[key]]<-ans;all_dg[[key]]<-data.frame(key=key,curve=v,repeat_id=r,fold=f,attempt=x$attempt,x$diagnostics$summary)
 precision[[key]]<-data.frame(key=key,max_score_mcse=max(ans$log_score_mcse),
 all_score_mcse=aggregate_score_mcse(seq_len(te$N)),
 high_score_mcse=aggregate_score_mcse(which(te$landscape==1)),
 low_score_mcse=aggregate_score_mcse(which(te$landscape==2)),
 max_half_difference=max(abs(ans$half_draw_score_difference)),
 max_naive_difference=max(abs(ans$log_predictive_density-ans$naive_log_predictive_density)),
 fit_md5=unname(tools::md5sum(fitpath)))
 write.csv(ans,file.path(root,"results",paste0(key,"_held_out.csv")),row.names=FALSE)
 write.csv(all_dg[[key]],dgpath,row.names=FALSE)
 write.csv(precision[[key]],precpath,row.names=FALSE)
 message("SCORED ",key)
}
if(length(all_scores)<30L) {
 message("PARTIAL SCORING: ",length(all_scores),"/30 accepted fits available; final aggregate not written.")
 quit(status=0)
}
d<-do.call(rbind,all_scores);stopifnot(nrow(d)==4800,!anyDuplicated(d[,c("plot_id","attribute","curve","repeat_id")]))
write.csv(d,file.path(root,"results/CV_held_out_predictions.csv"),row.names=FALSE)
write.csv(do.call(rbind,all_dg),file.path(root,"results/CV_sampling_diagnostics.csv"),row.names=FALSE)
write.csv(do.call(rbind,precision),file.path(root,"results/CV_score_precision.csv"),row.names=FALSE)
pr<-aggregate(cbind(log_predictive_density,squared_error,covered95,interval_width)~
 landscape+curve+repeat_id+plot_id+age,d,function(z)c(sum=sum(z),mean=mean(z)))
pr<-data.frame(pr[,c("landscape","curve","repeat_id","plot_id","age")],
 composite_log_score=pr$log_predictive_density[,"sum"],mse=pr$squared_error[,"mean"],
 coverage95=pr$covered95[,"mean"],mean_interval_width=pr$interval_width[,"mean"])
pa<-aggregate(cbind(composite_log_score,mse,coverage95,mean_interval_width)~landscape+curve+plot_id+age,pr,mean)
sum_rows<-pair_rows<-rep_rows<-list()
for(k in c("all","high","low")) {
 pp<-if(k=="all")pa else pa[pa$landscape==k,]
 pp_r<-if(k=="all")pr else pr[pr$landscape==k,]
 for(v in curves) {
  q<-pp[pp$curve==v,]
  sum_rows[[length(sum_rows)+1]]<-data.frame(landscape=k,curve=v,n_plots=nrow(q),
   composite_elpd=sum(q$composite_log_score),approximate_plot_se=sqrt(nrow(q)*var(q$composite_log_score)),
   cv_rmse=sqrt(mean(q$mse)),predictive_95_coverage=mean(q$coverage95),mean_interval_width=mean(q$mean_interval_width))
  for(r in 1:2) {
   z<-pp_r[pp_r$curve==v & pp_r$repeat_id==r,]
   rep_rows[[length(rep_rows)+1]]<-data.frame(landscape=k,curve=v,repeat_id=r,composite_elpd=sum(z$composite_log_score))
  }
 }
 for(pair in combn(curves,2,simplify=FALSE)) {
  a<-pp[pp$curve==pair[1],];b<-pp[pp$curve==pair[2],];b<-b[match(a$plot_id,b$plot_id),]
  delta<-a$composite_log_score-b$composite_log_score
  pair_rows[[length(pair_rows)+1]]<-data.frame(landscape=k,model_A=pair[1],model_B=pair[2],
   n_plots=length(delta),elpd_difference_A_minus_B=sum(delta),approximate_plot_se=sqrt(length(delta)*var(delta)),
   n_plots_A_higher=sum(delta>0),rmse_difference_A_minus_B=sqrt(mean(a$mse))-sqrt(mean(b$mse)))
 }
}
tables<-list(CV_model_comparison=do.call(rbind,sum_rows),CV_paired_model_differences=do.call(rbind,pair_rows),
 CV_repeat_comparison=do.call(rbind,rep_rows),CV_plot_scores=pr,CV_plot_scores_averaged=pa)
precision_all<-do.call(rbind,precision)
for(i in seq_len(nrow(tables$CV_model_comparison))) {
 k<-tables$CV_model_comparison$landscape[i];v<-tables$CV_model_comparison$curve[i]
 pp<-precision_all[grepl(paste0("^cv_",v,"_"),precision_all$key),paste0(k,"_score_mcse")]
 stopifnot(length(pp)==10)
 tables$CV_model_comparison$monte_carlo_SE[i]<-sqrt(sum(pp^2))/2
}
for(i in seq_len(nrow(tables$CV_paired_model_differences))) {
 p<-tables$CV_paired_model_differences[i,];z<-tables$CV_model_comparison
 se<-z$monte_carlo_SE[z$landscape==p$landscape & z$curve%in%c(p$model_A,p$model_B)]
 tables$CV_paired_model_differences$monte_carlo_SE[i]<-sqrt(sum(se^2))
}
compact<-tables$CV_model_comparison[tables$CV_model_comparison$landscape!="all",]
compact$elpd_difference_vs_exponential<-0;compact$difference_SE<-0
for(i in seq_len(nrow(compact)))if(compact$curve[i]!="exponential") {
 p<-tables$CV_paired_model_differences
 z<-p[p$landscape==compact$landscape[i] & p$model_A=="exponential" & p$model_B==compact$curve[i],]
 stopifnot(nrow(z)==1)
 compact$elpd_difference_vs_exponential[i]<--z$elpd_difference_A_minus_B
 compact$difference_SE[i]<-z$approximate_plot_se
}
tables$CV_compact_table<-compact
ap<-aggregate(cbind(log_predictive_density,squared_error,covered95)~landscape+curve+plot_id+attribute+label,d,mean)
attr_rows<-lapply(split(ap,interaction(ap$landscape,ap$curve,ap$attribute)),function(q) {
 data.frame(landscape=q$landscape[1],curve=q$curve[1],attribute=q$attribute[1],label=q$label[1],
 n_plots=nrow(q),elpd=sum(q$log_predictive_density),approximate_plot_se=sqrt(nrow(q)*var(q$log_predictive_density)),
 cv_rmse=sqrt(mean(q$squared_error)),predictive_95_coverage=mean(q$covered95))
})
tables$CV_attribute_comparison<-do.call(rbind,attr_rows)
for(nm in names(tables))write.csv(tables[[nm]],file.path(root,"results",paste0(nm,".csv")),row.names=FALSE)
print(tables$CV_model_comparison);print(tables$CV_paired_model_differences)
