#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(ggplot2))
args<-commandArgs(trailingOnly=TRUE)
if(any(!args%in%c('--preview','--plot-only')))stop('Only --preview and --plot-only are accepted')
preview<-'--preview'%in%args
plot_only<-'--plot-only'%in%args
sarg<-commandArgs(FALSE)[grepl('^--file=',commandArgs(FALSE))][1]
script<-gsub('~+~',' ',sub('^--file=','',sarg),fixed=TRUE)
root<-normalizePath(file.path(dirname(script),'..'))
metrics<-c('modularity','NODF','SCC_fraction','AUC_fixed_rewiring','AUC_fixed_extinction')
if(preview)metrics<-metrics[1:3]
terms<-c('age_z','cover_z','age_z:cover_z')
metric_names<-c(modularity='Modularity',NODF='Nestedness',SCC_fraction='SCC size',
  AUC_fixed_rewiring='AUC\nFixed rewiring',AUC_fixed_extinction='AUC\nFixed threshold')
term_names<-c(age_z='Restoration age',cover_z='Semi natural cover',`age_z:cover_z`='Age × cover')
files<-file.path(root,'results/posterior',paste0(metrics,'_draws.rds'))
stopifnot(all(file.exists(files)))
payload<-setNames(lapply(files,readRDS),metrics)
summaries<-setNames(lapply(metrics,function(m)read.csv(file.path(root,'results/posterior',
  paste0(m,'_summary.csv')))),metrics)
null_curves<-as.integer(round(seq(1,999,length.out=100)))
stopifnot(length(unique(null_curves))==100)
comparisons<-list();selected<-list();null_values<-list()
for(m in metrics) {
  obj<-payload[[m]];s<-summaries[[m]]
  stopifnot(identical(dim(obj$draws),c(2000L,4L,1000L)),
    all(terms%in%dimnames(obj$draws)[[2]]),all(s$n==50),all(s$county_levels==6))
  for(term in terms) {
    o<-s[s$iteration==0 & s$term==term,]
    n<-s[s$iteration>0 & s$term==term,]
    stopifnot(nrow(o)==1,nrow(n)==999,setequal(n$iteration,1:999),all(is.finite(n$median)))
    low<-(1+sum(n$median<=o$median))/1000
    high<-(1+sum(n$median>=o$median))/1000
    q<-unname(quantile(n$median,c(.025,.5,.975)))
    comparisons[[length(comparisons)+1]]<-data.frame(metric=m,term=term,
      observed_median=o$median,observed_lower95=o$q025,observed_upper95=o$q975,
      observed_probability_positive=o$probability_positive,
      null_median=q[2],null_lower95=q[1],null_upper95=q[3],
      median_departure=o$median-q[2],null_tail_lower=low,null_tail_upper=high,
      null_tail_two_sided=min(1,2*min(low,high)),null_realizations=999,n=50)
    null_values[[paste(m,term)]]<-data.frame(metric=m,term=term,
      iteration=n$iteration,null_posterior_median=n$median)
    selected[[paste(m,term)]]<-list(observed=obj$draws[,term,1],
      null_medians=n$median,null_posteriors=obj$draws[,term,null_curves+1L])
  }
}
comp<-do.call(rbind,comparisons)
comp$null_tail_BH<-p.adjust(comp$null_tail_two_sided,'BH')
if(!preview && !plot_only) {
  stopifnot(nrow(comp)==15)
  write.csv(comp,file.path(root,'results/Observed_null_slope_comparison.csv'),row.names=FALSE)
  write.csv(do.call(rbind,null_values),file.path(root,'results/Null_slope_reference_values.csv'),row.names=FALSE)
}



limits<-range(unlist(lapply(selected,function(x)c(quantile(x$observed,c(.001,.999)),
  range(x$null_medians),apply(x$null_posteriors,2,quantile,probs=c(.001,.999))))))
lim<-ceiling(max(abs(limits))*4)/4
xlim<-c(-lim,lim)
curves<-list();thin<-list();k<-0L;j<-0L
for(m in metrics)for(term in terms) {
  x<-selected[[paste(m,term)]]
  for(type in c('Observed posterior','Null reference')) {
    values<-if(type=='Observed posterior')x$observed else x$null_medians
    stopifnot(sd(values)>0)
    d<-density(values,from=xlim[1],to=xlim[2],n=512)
    k<-k+1L;curves[[k]]<-data.frame(metric=m,term,type,x=d$x,density=d$y)
  }
  for(ii in seq_len(ncol(x$null_posteriors))) {
    d<-density(x$null_posteriors[,ii],from=xlim[1],to=xlim[2],n=512)
    j<-j+1L;thin[[j]]<-data.frame(metric=m,term,iteration=null_curves[ii],x=d$x,density=d$y)
  }
}
curves<-do.call(rbind,curves);thin<-do.call(rbind,thin)
ymax<-tapply(c(curves$density,thin$density),c(curves$metric,thin$metric),max)
points<-rbind(data.frame(metric=comp$metric,term=comp$term,type='Observed posterior',
  x=comp$observed_median,lower=comp$observed_lower95,upper=comp$observed_upper95),
  data.frame(metric=comp$metric,term=comp$term,type='Null reference',
    x=comp$null_median,lower=comp$null_lower95,upper=comp$null_upper95))
points$y<- -unname(ymax[points$metric])*ifelse(points$type=='Observed posterior',.10,.23)
format_facets<-function(d) {
  d$metric<-factor(d$metric,levels=metrics,labels=unname(metric_names[metrics]))
  d$term<-factor(d$term,levels=terms,labels=unname(term_names[terms]));d
}
curves<-format_facets(curves);thin<-format_facets(thin);points<-format_facets(points)
curves$type<-factor(curves$type,levels=c('Observed posterior','Null reference'))
points$type<-factor(points$type,levels=c('Observed posterior','Null reference'))
colors<-c('Observed posterior'='#D95F02','Null reference'='#7570B3')
p<-ggplot()+
  geom_vline(xintercept=0,linetype='dashed',linewidth=.42,colour='black')+
  geom_line(data=thin,aes(x,density,group=iteration),colour='#999999',alpha=.10,linewidth=.30)+
  geom_line(data=curves,aes(x,density,colour=type),linewidth=.80)+
  geom_segment(data=points,aes(x=lower,xend=upper,y=y,yend=y,colour=type),linewidth=.48)+
  geom_point(data=points,aes(x,y,colour=type),size=2.1)+
  facet_grid(metric~term,scales='free_y',switch='y')+
  scale_colour_manual(values=colors,name=NULL)+
  scale_x_continuous(limits=xlim,breaks=scales::breaks_pretty(n=5))+
  scale_y_continuous(position='right',breaks=function(lim)pretty(c(0,lim[2]),n=3),
    expand=expansion(mult=c(.06,.08)))+
  labs(x='Standardized model coefficient',y='Density')+
  theme_classic(base_size=10.5)+theme(
    strip.background=element_rect(fill='#D0D0D0',colour='white',linewidth=1),
    strip.text=element_text(colour='black',size=10.5),strip.placement='outside',
    strip.text.y.left=element_text(angle=90),
    axis.text=element_text(colour='black',size=9),axis.line=element_line(linewidth=.35),
    axis.ticks=element_line(linewidth=.3),legend.position='top',
    legend.text=element_text(size=10),panel.spacing=grid::unit(.7,'lines'),
    plot.margin=margin(6,8,6,8))
folder<-if(preview)'results/diagnostics'else'figures'
name<-if(preview)'Structure_slope_preview'else'Observed_null_network_slopes'
for(ext in c('png','pdf'))ggsave(file.path(root,folder,paste0(name,'.',ext)),p,
  width=9.0,height=if(preview)7.0 else 10.5,dpi=360,bg='white')
if(!preview && !plot_only) {
  write.csv(data.frame(iteration=null_curves),file.path(root,'results/diagnostics/plotted_null_iterations.csv'),row.names=FALSE)
  capture.output(sessionInfo(),file=file.path(root,'results/diagnostics/figure_session_info.txt'))
}
print(comp[,c('metric','term','observed_median','null_median','null_tail_two_sided','null_tail_BH')],row.names=FALSE)
