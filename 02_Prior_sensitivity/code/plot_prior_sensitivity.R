suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
args<-commandArgs(TRUE);stopifnot(length(args)==1)
root<-normalizePath(args[1]);out<-file.path(root,'results');fig<-file.path(root,'figures')
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
bs<-readRDS(file.path(dirname(root),'01_Primary_recovery/inputs/setup.rds'))$base_setup
variants<-c('baseline','broader_mu','broader_sigma','broader_both')
su<-read.csv(file.path(out,'prior_posterior_summary.csv'))
ct<-read.csv(file.path(out,'prior_landscape_contrasts.csv'))
stopifnot(nrow(su)==128,nrow(ct)==64)
colors<-c(baseline='#000000',broader_mu='#555555',broader_sigma='#999999',broader_both='#B8B8B8')
shapes<-c(baseline=16,broader_mu=1,broader_sigma=17,broader_both=2)
legend_labels<-c('Primary priors','Broader mean-rate prior','Broader variation prior','Both broader')
labels<-bs$labels
prepare<-function(d){d$label<-factor(d$label,levels=rev(labels));d$variant<-factor(d$variant,levels=variants);d}
style<-theme_minimal(base_size=12,base_family='Helvetica')+theme(panel.grid.minor=element_blank(),
 panel.grid.major.y=element_line(color='#E3E3E3',linewidth=.3),
 axis.title.x=element_text(size=11,margin=margin(t=8)),axis.text=element_text(color='black',size=11),
 plot.title=element_text(size=12,face='bold',hjust=0),legend.title=element_blank(),legend.position='bottom',
 legend.text=element_text(size=11),legend.key.width=unit(1.1,'lines'),plot.margin=margin(6,5,6,5))
baseplot<-function(d,show_y=TRUE){
 ggplot(prepare(d),aes(y=label,color=variant,shape=variant,group=variant))+
  scale_y_discrete(drop=FALSE)+scale_color_manual(values=colors,breaks=variants,labels=legend_labels,drop=FALSE)+
  scale_shape_manual(values=shapes,breaks=variants,labels=legend_labels,drop=FALSE)+
  style+labs(y=NULL)+theme(axis.text.y=if(show_y)element_text(size=11) else element_blank())
}
stopifnot(all(su$T90_lower>0))
make_t90<-function(g,title,show_y=TRUE){
 z<-su[su$landscape==g,]
 baseplot(z,show_y)+geom_errorbar(aes(xmin=T90_lower,xmax=T90_upper,x=T90_median),orientation='y',
  width=.35,position=position_dodge(.75),linewidth=.45)+
 geom_point(aes(x=T90_median),position=position_dodge(.75),size=1.6)+
 scale_x_log10(breaks=if(g=='high')c(5,10,20,50,100) else c(10,30,100,300,1000))+
 labs(title=title,x='Time to 90% recovery (years)')
}
fig14<-(make_t90('high','a  High semi-natural habitat cover')+
 make_t90('low','b  Low semi-natural habitat cover',FALSE))+
 plot_layout(guides='collect') & theme(legend.position='bottom') &
 guides(color=guide_legend(nrow=2,byrow=TRUE),shape=guide_legend(nrow=2,byrow=TRUE))
pa<-baseplot(ct)+geom_vline(xintercept=1,linetype=2,color='grey60',linewidth=.4)+
 geom_errorbar(aes(xmin=rate_ratio_lower,xmax=rate_ratio_upper,x=rate_ratio_median),orientation='y',
  width=.35,position=position_dodge(.75),linewidth=.45)+
 geom_point(aes(x=rate_ratio_median),position=position_dodge(.75),size=1.5)+
 scale_x_log10(breaks=c(1,3,10,30))+labs(title='a  Recovery-rate ratio',x='High / low ratio')+
 guides(color=guide_legend(nrow=2,byrow=TRUE),shape=guide_legend(nrow=2,byrow=TRUE))
maxchange<-max(abs(su$R30_change_pp));xlim<-max(.2,maxchange*1.15)
make_r30<-function(g,title){
 z<-su[su$landscape==g&su$variant!='baseline',]
 baseplot(z,FALSE)+geom_vline(xintercept=0,linetype=2,color='grey60',linewidth=.4)+
  geom_point(aes(x=R30_change_pp),position=position_dodge(.65),size=1.8)+
  scale_x_continuous(limits=c(-xlim,xlim),breaks=c(-floor(xlim),0,floor(xlim)))+
  labs(title=title,x='Change (pp)')+
  guides(color='none',shape='none')
}
fig15<-(pa+make_r30('high','b  High cover')+make_r30('low','c  Low cover'))+
 plot_layout(guides='collect',widths=c(1.5,1,1)) & theme(legend.position='bottom')
for(nm in c('Supplementary_Fig_14','Supplementary_Fig_15')){
 p<-if(nm=='Supplementary_Fig_14')fig14 else fig15
 ggsave(file.path(fig,paste0(nm,'.png')),p,width=8.5,height=7.2,dpi=450,bg='white',device=ragg::agg_png)
 ggsave(file.path(fig,paste0(nm,'.pdf')),p,width=8.5,height=7.2,bg='white',useDingbats=FALSE)
}
