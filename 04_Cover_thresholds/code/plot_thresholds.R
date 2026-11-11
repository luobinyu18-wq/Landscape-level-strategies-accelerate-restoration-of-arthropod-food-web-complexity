suppressPackageStartupMessages(library(ggplot2))
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)%in%c(1L,2L))
figure18_only<-length(args)==2L&&args[2]=='figure18'
root<-normalizePath(args[1]);out<-file.path(root,'figures')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
su<-read.csv(file.path(root,'results/recovery_summary.csv'))
ct<-read.csv(file.path(root,'results/landscape_contrasts.csv'))
stopifnot(nrow(su)==128L,nrow(ct)==64L)
scenarios<-c('baseline','q33','q50','q67')
legend<-c(baseline='Primary grouping',q33='33rd percentile (15.61%)',
 q50='50th percentile (24.37%)',q67='67th percentile (34.95%)')
colours<-c(baseline='#151515',q33='#424242',q50='#707070',q67='#919191')
shapes<-c(baseline=16,q33=17,q50=15,q67=18)
labels<-unique(su$label[su$scenario=='baseline'&su$landscape=='high'])
prep<-function(d){d$scenario<-factor(d$scenario,levels=scenarios);d$label<-factor(d$label,levels=rev(labels));d}
sty<-theme_bw(base_size=9,base_family='Helvetica')+
 theme(panel.grid.minor=element_blank(),panel.grid.major.y=element_blank(),
  panel.grid.major.x=element_line(colour='#E6E6E6',linewidth=.25),
  panel.border=element_rect(linewidth=.4,colour='#6B6B6B'),
  strip.background=element_rect(fill='#F1F1F1',linewidth=.4,colour='#777777'),
  strip.text=element_text(size=9.3,face='bold'),
  axis.text=element_text(colour='#222222'),axis.text.y=element_text(size=8.5),
  axis.title.x=element_text(size=9.3,margin=margin(t=6)),
  axis.ticks=element_line(linewidth=.3),axis.ticks.length=grid::unit(.065,'in'),
  legend.position='bottom',legend.title=element_blank(),legend.text=element_text(size=8.4),
  legend.key.width=grid::unit(.23,'in'),legend.spacing.x=grid::unit(.06,'in'),
  legend.margin=margin(4,0,0,0),legend.box.spacing=grid::unit(.04,'in'),
  panel.spacing=grid::unit(.14,'in'),plot.margin=margin(6,6,3,3))
common<-list(geom_errorbar(aes(xmin=lower,xmax=upper),orientation='y',width=.25,
   position=position_dodge(.78),linewidth=.35),
  geom_point(position=position_dodge(.78),size=1.3,stroke=.2),
  scale_colour_manual(values=colours,labels=legend),scale_shape_manual(values=shapes,labels=legend),
  guides(colour=guide_legend(nrow=2,byrow=TRUE),shape=guide_legend(nrow=2,byrow=TRUE)),sty)
tt<-prep(data.frame(scenario=su$scenario,label=su$label,median=su$T90_median,
 lower=su$T90_lower,upper=su$T90_upper,
 panel=factor(su$landscape,levels=c('high','low'),labels=c('High cover','Low cover'))))
stopifnot(all(is.finite(as.matrix(tt[,c('lower','median','upper')]))),all(tt$lower>=0))
tx<-if(all(tt$lower>0))scale_x_log10(breaks=c(1,3,10,30,100,300,1000,3000,10000),
 labels=function(x)format(x,scientific=FALSE,trim=TRUE)) else
 scale_x_continuous(trans=scales::pseudo_log_trans(sigma=1,base=10),breaks=c(0,3,10,30,100,300,1000,3000,10000))
p<-ggplot(tt,aes(x=median,y=label,colour=scenario,shape=scenario))+common+
 facet_wrap(~panel,nrow=1)+tx+
 labs(x=if(all(tt$lower>0))'Projected time to 90% recovery (years, logarithmic scale)' else
 'Projected time to 90% recovery (years, pseudo-logarithmic scale)',y=NULL)
if(!figure18_only) {
 ggsave(file.path(out,'Supplementary_Fig_17.png'),p,width=6.6,height=6.6,dpi=450,bg='white')
 ggsave(file.path(out,'Supplementary_Fig_17.pdf'),p,width=6.6,height=6.6)
}
rr<-data.frame(scenario=su$scenario,label=su$label,median=su$lambda_median,
 lower=su$lambda_lower,upper=su$lambda_upper,panel=ifelse(su$landscape=='high','High cover','Low cover'))
rt<-data.frame(scenario=ct$scenario,label=ct$label,median=ct$rate_ratio_median,
 lower=ct$rate_ratio_lower,upper=ct$rate_ratio_upper,panel='High / low rate ratio')
rr<-prep(rbind(rr,rt));rr$panel<-factor(rr$panel,levels=c('High cover','Low cover','High / low rate ratio'))
stopifnot(all(is.finite(as.matrix(rr[,c('lower','median','upper')]))),all(rr$lower>0))
lim<-range(rr$lower[rr$panel!='High / low rate ratio'],rr$upper[rr$panel!='High / low rate ratio'])
dummy<-expand.grid(panel=levels(rr$panel)[1:2],median=lim,label=levels(rr$label)[1])
dummy$panel<-factor(dummy$panel,levels=levels(rr$panel))
vl<-data.frame(panel=factor('High / low rate ratio',levels=levels(rr$panel)),x=c(1,10),lt=c('dashed','dotted'))
p2<-ggplot(rr,aes(x=median,y=label,colour=scenario,shape=scenario))+common+
 geom_blank(data=dummy,aes(x=median,y=label),inherit.aes=FALSE)+
 geom_vline(data=vl,aes(xintercept=x,linetype=lt),colour='#8B8B8B',linewidth=.35)+
 scale_linetype_identity()+facet_wrap(~panel,nrow=1,scales='free_x')+
 scale_x_log10(breaks=function(lim){b<-c(.001,.003,.01,.03,.1,.3,1,3,10,30,100);b[b>=lim[1]&b<=lim[2]]},
   labels=function(x)format(x,scientific=FALSE,trim=TRUE))+
 labs(x='Recovery rate\n(per year, log scale)',y=NULL)

p2g<-ggplotGrob(p2)
axis_title<-which(p2g$layout$name=='xlab-b')
panel_cols<-p2g$layout[grepl('^panel-',p2g$layout$name),c('l','r')]
panel_cols<-panel_cols[order(panel_cols$l),,drop=FALSE]
stopifnot(length(axis_title)==1L,nrow(panel_cols)==3L)
p2g$grobs[[axis_title]]<-grid::nullGrob()
axis_labels<-c('Recovery rate\n(per year, log scale)','Recovery rate\n(per year, log scale)',
 'High / low rate ratio\n(log scale)')
for(i in seq_along(axis_labels)) p2g<-gtable::gtable_add_grob(p2g,
 grid::textGrob(axis_labels[i],x=.5,y=.5,
  gp=grid::gpar(fontfamily='Helvetica',fontsize=9.3,lineheight=1.1)),
 t=p2g$layout$t[axis_title],b=p2g$layout$b[axis_title],
 l=panel_cols$l[i],r=panel_cols$r[i],clip='off',name=paste0('facet-x-title-',i))
ggsave(file.path(out,'Supplementary_Fig_18.png'),p2g,width=6.6,height=7,dpi=450,bg='white')
ggsave(file.path(out,'Supplementary_Fig_18.pdf'),p2g,width=6.6,height=7)
check<-data.frame(figure=c('17','18'),intervals=c(nrow(tt),nrow(rr)),
 all_intervals_finite=c(all(is.finite(tt$lower)&is.finite(tt$upper)),all(is.finite(rr$lower)&is.finite(rr$upper))),
 minimum_lower=c(min(tt$lower),min(rr$lower)),maximum_upper=c(max(tt$upper),max(rr$upper)),
 numeric_axis_limits_set=FALSE,arbitrary_clipping=FALSE)
print(check)
