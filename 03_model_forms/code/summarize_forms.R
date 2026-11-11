source(file.path(commandArgs(trailingOnly=TRUE)[1],"code/common.R"))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(patchwork))
mode<-if(length(args)>=2L)args[2] else "summarize"
stopifnot(mode %in% c("summarize","display","plot"))
trajectory_basis<-"typical_county_u_zero; recovery_percent_relative_to_draw_and_landscape_specific_U"
observation_basis<-"100 * frozen response / matching landscape primary exponential posterior median U; no county adjustment; no age jitter"
display_files<-c("results/trajectories.csv","results/figure16_observations.csv",
 "../01_Primary_recovery/fits/distributional_AIG.rds","fits/full_logistic.rds","fits/full_power_tail.rds",
 "../01_Primary_recovery/inputs/setup.rds","results/recovery_summary.csv")
manifest_path<-file.path(root,"inputs/runtime_metadata/figure16_display_manifest.csv")
dir.create(dirname(manifest_path),recursive=TRUE,showWarnings=FALSE)
if(mode=="plot") {
 if(!file.exists(manifest_path))stop("Missing normalized Figure 16 display cache. Rerun with 'display' instead of 'plot'; no refitting is needed.")
 manifest<-read.csv(manifest_path,stringsAsFactors=FALSE)
 if(!identical(manifest$path,display_files) ||
    !identical(manifest$md5,unname(tools::md5sum(file.path(root,display_files)))))
  stop("Stale or altered Figure 16 display cache. Rerun with 'display' instead of 'plot'; no refitting is needed.")
 rr<-read.csv(file.path(root,"results/recovery_summary.csv"))
 ct<-read.csv(file.path(root,"results/landscape_contrasts.csv"))
 tr<-read.csv(file.path(root,"results/trajectories.csv"))
 obs<-read.csv(file.path(root,"results/figure16_observations.csv"))
} else {
fits<-list(exponential=readRDS(file.path(primary_dir,"fits/distributional_AIG.rds")),
 logistic=readRDS(file.path(root,"fits/full_logistic.rds")),power_tail=readRDS(file.path(root,"fits/full_power_tail.rds")))
stopifnot(all(vapply(fits,function(x)isTRUE(x$diagnostics$summary$pass),logical(1))))
summary_rows<-contrast_rows<-trajectory_rows<-dg_rows<-list()
for(v in curves) {
 x<-fits[[v]];d<-x$data;dd<-as.matrix(x$fit);nd<-nrow(dd)
 time<-vector("list",2);dg_rows[[v]]<-data.frame(curve=v,x$diagnostics$summary)
 for(g in 1:2) {
  time[[g]]<-matrix(NA_real_,nd,16)
  for(j in 1:16) {
   b<-dd[,sprintf("b[%d,%d]",g,j)];U<-dd[,sprintf("U[%d,%d]",g,j)];cc<-d$c[g,j];amp<-U-cc
   if(v=="exponential") tt<-pmax(0,log(amp/(.1*U))/b)
   else if(v=="logistic") tt<-pmax(0,(log(9)-log(cc/amp))*log(2)/(b*log((U+cc)/cc)))
   else tt<-pmax(0,(.9*U-cc)/(.1*U)*log(2)/b)
   time[[g]][,j]<-tt
   qt<-q3(tt);qb<-q3(b);qu<-q3(U)
   summary_rows[[length(summary_rows)+1]]<-data.frame(curve=v,landscape=c("high","low")[g],
    attribute=bs$codes[j],label=bs$labels[j],lambda_lower=qb[1],lambda_median=qb[2],lambda_upper=qb[3],
    T90_lower=qt[1],T90_median=qt[2],T90_upper=qt[3],probability_T90_zero=mean(tt==0),
    target_lower=qu[1],target_median=qu[2],target_upper=qu[3])
   
   
   stopifnot(all(is.finite(U)),all(U>0),all(amp>0),all(b>0))
   for(t in seq(0,120,by=.5)) {
    z<-b*t
    if(v=="exponential") yy<-cc+amp*(-expm1(-z))
    else if(v=="logistic") yy<-U*plogis(log(cc/amp)+z*log((U+cc)/cc)/log(2))
    else {z<-z/log(2);yy<-cc+amp*z/(1+z)}
    yy<-100*yy/U
    stopifnot(all(is.finite(yy)),all(yy<=100+1e-10))
    qq<-q3(yy)
    trajectory_rows[[length(trajectory_rows)+1]]<-data.frame(curve=v,landscape=c("high","low")[g],
     attribute=bs$codes[j],label=bs$labels[j],age=t,lower=qq[1],median=qq[2],upper=qq[3],
     estimand=trajectory_basis)
   }
   
   half<-log(2)/b
   if(v=="exponential") at_half<-cc+amp*(-expm1(-b*half))
   else if(v=="logistic") at_half<-U*plogis(log(cc/amp)+b*half*log((U+cc)/cc)/log(2))
   else {z<-b*half/log(2);at_half<-cc+amp*z/(1+z)}
   stopifnot(max(abs(at_half-(cc+U)/2))<1e-8)
  }
 }
 for(j in 1:16) {
  rate_ratio<-dd[,sprintf("b[1,%d]",j)]/dd[,sprintf("b[2,%d]",j)]
  ratio<-time[[2]][,j]/time[[1]][,j]
  finite<-is.finite(ratio);qt<-ratio_q3(ratio);qr<-q3(rate_ratio)
  contrast_rows[[length(contrast_rows)+1]]<-data.frame(curve=v,attribute=bs$codes[j],label=bs$labels[j],
   lambda_ratio_lower=qr[1],lambda_ratio_median=qr[2],lambda_ratio_upper=qr[3],
   T90_ratio_lower=qt[1],T90_ratio_median=qt[2],T90_ratio_upper=qt[3],
   probability_high_faster=mean(time[[1]][,j]<time[[2]][,j]),nonfinite_ratio_draws=sum(!finite),
   probability_both_T90_zero=mean(time[[1]][,j]==0 & time[[2]][,j]==0))
 }
}
rr<-do.call(rbind,summary_rows);ct<-do.call(rbind,contrast_rows);tr<-do.call(rbind,trajectory_rows)
for(nm in c("rr","ct","tr"))stopifnot(nrow(get(nm))>0)
if(mode!="display") {
 write.csv(rr,file.path(root,"results/recovery_summary.csv"),row.names=FALSE)
 write.csv(ct,file.path(root,"results/landscape_contrasts.csv"),row.names=FALSE)
 write.csv(do.call(rbind,dg_rows),file.path(root,"results/full_sampling_diagnostics.csv"),row.names=FALSE)
} else {
 
 for(nm in c("rr","ct")) {
  path<-file.path(root,"results",if(nm=="rr")"recovery_summary.csv" else "landscape_contrasts.csv")
  stopifnot(isTRUE(all.equal(get(nm),read.csv(path),check.attributes=FALSE,tolerance=1e-12)))
 }
}
write.csv(tr,file.path(root,"results/trajectories.csv"),row.names=FALSE)
obs<-bs$long
targets<-rr[rr$curve=="exponential",c("landscape","attribute","target_median")]
target_key<-paste(targets$landscape,targets$attribute)
stopifnot(!anyDuplicated(target_key))
obs$U_median<-targets$target_median[match(paste(obs$landscape,obs$attribute),target_key)]


obs$observed_recovery<-100*obs$response/obs$U_median
obs$display_basis<-observation_basis
write.csv(obs,file.path(root,"results/figure16_observations.csv"),row.names=FALSE)
write.csv(data.frame(path=display_files,md5=unname(tools::md5sum(file.path(root,display_files)))),
 manifest_path,row.names=FALSE)
}


expected<-expand.grid(curve=curves,landscape=c("high","low"),attribute=bs$codes,age=seq(0,120,by=.5),
 stringsAsFactors=FALSE)
key<-function(x)do.call(paste,c(x[c("curve","landscape","attribute","age")],sep="|"))
stopifnot("estimand" %in% names(tr),all(tr$estimand==trajectory_basis),
 nrow(tr)==nrow(expected),!anyDuplicated(key(tr)),setequal(key(tr),key(expected)),
 all(is.finite(as.matrix(tr[c("lower","median","upper")]))),
 all(tr$lower<=tr$median),all(tr$median<=tr$upper),all(tr$upper<=100+1e-10),
 "display_basis" %in% names(obs),all(obs$display_basis==observation_basis),
 nrow(obs)==nrow(bs$long),!anyDuplicated(obs[c("plot_id","attribute")]),
 isTRUE(all.equal(obs[names(bs$long)],bs$long,check.attributes=FALSE,tolerance=1e-12)),
 all(is.finite(obs$U_median)),all(obs$U_median>0),all(is.finite(obs$observed_recovery)),
 max(abs(obs$observed_recovery-100*obs$response/obs$U_median))<1e-10)
order_labels<-c("Pollination","Herbivory control","Canopy energy\nflux","Canopy\ninteractions",
 "Ground-active\nenergy flux","Ground-active\ninteractions","Decomposition","Fungal channel",
 "Bacterial channel","SCC size","Error sensitivity","Attack sensitivity",
 "Directed\nconnectance","Modularity","Nestedness","AUC")
tr$facet<-factor(tr$attribute,levels=bs$codes,labels=order_labels)
obs$facet<-factor(obs$attribute,levels=bs$codes,labels=order_labels)
names_curve<-c(exponential="Negative exponential",logistic="Anchored logistic",power_tail="Hyperbolic power tail")
tr$curve<-factor(tr$curve,levels=curves)
curve_colours<-c(exponential="#0072B2",logistic="#D55E00",power_tail="#009E73")
build<-function(k) {
 line<-tr[tr$landscape==k,];points<-obs[obs$landscape==k,]
 within<-points[points$observed_recovery<=100,]
 overflow<-points[points$observed_recovery>100,]
 overflow$boundary_marker_y<-103.2
 ggplot(line,aes(age,median,linetype=curve,colour=curve,group=curve))+
  geom_hline(yintercept=100,colour="grey75",linewidth=.25,linetype="dotted")+
  geom_vline(xintercept=30,colour="grey55",linewidth=.3,linetype="dashed")+
  geom_ribbon(aes(ymin=lower,ymax=upper,fill=curve),alpha=.10,colour=NA,show.legend=FALSE)+
  geom_point(data=within,aes(age,observed_recovery),inherit.aes=FALSE,colour="grey60",size=.4,alpha=.6)+
  geom_point(data=overflow,aes(age,boundary_marker_y),inherit.aes=FALSE,shape=2,
   colour="grey50",size=.85,stroke=.25,alpha=.8)+
  geom_line(linewidth=.5)+
  facet_wrap(~facet,ncol=4)+
  scale_linetype_manual(values=c(exponential="solid",logistic="longdash",power_tail="dotted"),labels=names_curve)+
  scale_colour_manual(values=curve_colours,labels=names_curve)+
  scale_fill_manual(values=curve_colours,labels=names_curve,guide="none")+
  scale_x_continuous(limits=c(0,120),breaks=c(0,60,120),expand=expansion(mult=c(.015,.035)))+
  scale_y_continuous(breaks=c(0,50,100),expand=expansion(mult=0))+
  coord_cartesian(ylim=c(-5,105),clip="on")+
  labs(title=paste0(if(k=="high")"High" else "Low"," semi-natural habitat cover"),
   x="Restoration age (years)",y="Relative recovery (%)",colour=NULL,linetype=NULL)+
  theme_bw(base_size=10.3,base_family="Helvetica")+
  theme(plot.title=element_text(size=12.8,face="bold",margin=margin(b=8)),
   strip.background=element_blank(),strip.text=element_text(size=10,margin=margin(t=4,b=3)),
   panel.grid.minor=element_blank(),panel.grid.major=element_line(colour="grey94",linewidth=.2),
   panel.border=element_rect(colour="grey80",linewidth=.25),axis.ticks=element_line(linewidth=.2),
   axis.text=element_text(colour="grey25",size=8.6),axis.title=element_text(size=10.4),
   panel.spacing=unit(.11,"in"),panel.spacing.x=unit(.22,"in"),legend.position="bottom",legend.text=element_text(size=9.8),
   legend.key.width=unit(.5,"in"),plot.margin=margin(5,6,5,4))
}
p<-build("high")/build("low")+plot_layout(guides="collect")&theme(legend.position="bottom")
ggsave(file.path(root,"figures/Supplementary_Fig_16.png"),p,width=9.5,height=10.2,dpi=500,bg="white")
ggsave(file.path(root,"figures/Supplementary_Fig_16.pdf"),p,width=9.5,height=10.2,device="pdf",useDingbats=FALSE,bg="white")
print(aggregate(T90_median~curve+landscape,rr,range));print(aggregate(T90_ratio_lower~curve,ct,min))
cat("Upper-bound triangles (>100% observations):",sum(obs$observed_recovery>100),"\n")
if(!is.null(warnings()))print(head(warnings(),3))
