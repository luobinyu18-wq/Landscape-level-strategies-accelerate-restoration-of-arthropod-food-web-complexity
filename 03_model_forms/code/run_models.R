source(file.path(commandArgs(trailingOnly=TRUE)[1],"code/common.R"))
stopifnot(length(args)%in%c(2L,3L),args[2]%in%c("full","cv"))
selected_curves<-if(length(args)==3L)args[3]else curves
stopifnot(all(selected_curves%in%curves))
old_folds<-file.path(root,"inputs/fold_assignments.csv")
folds<-read.csv(old_folds);p<-bs$plots
stopifnot(!anyDuplicated(folds[,c("plot_id","repeat_id")]),all(table(folds$plot_id)==2),
 setequal(folds$plot_id,p$plot_id),all(folds$age==p$age[match(folds$plot_id,p$plot_id)]),
 all(folds$landscape==p$landscape[match(folds$plot_id,p$plot_id)]))
write.csv(bs$long,file.path(root,"inputs/model_inputs.csv"),row.names=FALSE)
protected<-unique(c(file.path(primary_dir,c("inputs/setup.rds","fits/distributional_AIG.rds","code/distributional_aig.stan")),old_folds))
hashes<-tools::md5sum(protected)
write_json(list(source_md5=as.list(hashes),repetitions=2,folds=5,joint_CV_fits=30,
 primary_model="county random effect + landscape-specific distributional AIG",sigma_prior_scale=30,
 reference_information_held_constant_across_folds=TRUE,reference_counts=c(high=4L,low=6L)),
 file.path(root,"inputs/source_manifest.json"),pretty=TRUE,auto_unbox=TRUE)
sm<-NULL
if(args[2]=="full") {
 for(v in intersect(selected_curves,curves[-1])) {d<-dat;d$curve<-match(v,curves);x<-fit_job(sm,d,paste0("full_",v),seed_offset=match(v,curves)*100)}
} else {
 for(r in 1:2)for(f in 1:5)for(v in selected_curves) {
  key<-paste0("cv_",v,"_r",r,"_f",f)
  ids<-folds$plot_id[folds$repeat_id==r & folds$fold==f]
  it<-which(bs$long$plot_id%in%ids);itr<-which(!bs$long$plot_id%in%ids)
  stopifnot(length(it)==16*length(ids),!length(intersect(bs$long$plot_id[it],bs$long$plot_id[itr])),
   setequal(dat$county[itr],1:6),all(dat$county[it]%in%dat$county[itr]))
  d<-dat;d$curve<-match(v,curves)
  train<-subset_data(d,itr);test<-subset_data(d,it)
  x<-fit_job(sm,train,key,cv=TRUE,seed_offset=r*10000+f*1000+match(v,curves)*100)
  meta<-list(test_data=test,test_rows=bs$long[it,],training_plot_ids=unique(bs$long$plot_id[itr]),
   test_plot_ids=ids,repeat_id=r,fold=f,curve=v,key=key)
  saveRDS(meta,file.path(root,"inputs",paste0(key,"_holdout.rds")))
  message("COMPLETED ",key)
 }
}
stopifnot(identical(tools::md5sum(protected),hashes))
capture.output(sessionInfo(),file=file.path(root,"results/sessionInfo.txt"))
