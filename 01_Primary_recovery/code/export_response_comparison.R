suppressPackageStartupMessages({library(ggplot2);library(scales);library(jsonlite)})
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
root <- normalizePath(args[[1]],mustWork=TRUE)
out <- file.path(root,'figures/response_comparisons')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
sources <- c(no_county=file.path(root,'inputs/model_comparisons/no_county_recovery_summary.csv'),
  primary=file.path(root,'results/recovery_summary.csv'),
  fixed_group_mean=file.path(dirname(root),'05_AIG_SD_sensitivity/results/recovery_summary.csv'))
hash_before <- tools::md5sum(sources)
all_primary <- read.csv(sources[['primary']])
primary <- all_primary[all_primary$model=='landscape_target',]
old <- read.csv(sources[['no_county']]);old <- old[old$model=='baseline',]
fixed <- read.csv(sources[['fixed_group_mean']]);fixed <- fixed[fixed$scenario=='mean',]
cols <- c('landscape','attribute','label','T90_lower','T90_median','T90_upper','lambda_lower','lambda_median','lambda_upper')
codes <- c('B','C','D','E','F','G','H','I','J','K','M','N','O','P','Q','R')
labels <- c('Pollination','Herbivory control','Canopy energy flux','Canopy interactions',
 'Ground-active energy flux','Ground-active interactions','Decomposition','Fungal channel',
 'Bacterial channel','SCC size','Error sensitivity','Attack sensitivity','Directed connectance',
 'Modularity','Nestedness','AUC')
for (d in list(primary,old,fixed)) {
  stopifnot(nrow(d)==32L,!anyDuplicated(d[,c('landscape','attribute')]),
    all(d$label==labels[match(d$attribute,codes)]),
    all(is.finite(as.matrix(d[,c('T90_lower','T90_median','T90_upper')]))),
    all(d$T90_lower>0),all(d$T90_lower<=d$T90_median),all(d$T90_median<=d$T90_upper))
}
export <- function(p,name,width,height) {
  ggsave(file.path(out,paste0(name,'.png')),p,width=width,height=height,dpi=450,bg='white')
  ggsave(file.path(out,paste0(name,'.pdf')),p,width=width,height=height,
    device=grDevices::pdf,encoding='WinAnsi.enc',useDingbats=FALSE)
}


first <- rbind(data.frame(old[,cols],model='Previous model (no county effects)'),
               data.frame(primary[,cols],model='Adopted model'))
write.csv(first,file.path(out,'image1_comparison_data.csv'),row.names=FALSE)
first$label <- factor(first$label,levels=rev(labels))
first$landscape <- factor(first$landscape,levels=c('high','low'),
  labels=c('High semi-natural habitat cover','Low semi-natural habitat cover'))
first$model <- factor(first$model,levels=c('Previous model (no county effects)','Adopted model'))
theme_set(theme_classic(base_size=10,base_family='Helvetica'))
basic <- theme(strip.background=element_blank(),strip.text=element_text(face='bold',size=11),
 legend.position='top',legend.title=element_blank(),axis.title.y=element_blank(),
 panel.spacing.x=grid::unit(16,'pt'),axis.text=element_text(colour='#222222'),
 axis.line=element_line(linewidth=.3),axis.ticks=element_line(linewidth=.3),plot.margin=margin(8,12,8,8))
p1 <- ggplot(first,aes(x=T90_median,y=label,colour=model,shape=model))+
 geom_errorbar(aes(xmin=T90_lower,xmax=T90_upper),orientation='y',width=.18,
   linewidth=.35,position=position_dodge(width=.5))+
 geom_point(size=1.65,stroke=.55,position=position_dodge(width=.5))+
 scale_colour_manual(values=c('#A0A0A0','#000000'))+scale_shape_manual(values=c(1,16))+
 scale_x_log10()+facet_wrap(~landscape,ncol=2)+basic+
 labs(x='Projected time to 90% of reference (years; log scale)')
export(p1,'image1_latest',9,7)


model_levels <- c('fixed_AIG','distributional_AIG')
second <- rbind(data.frame(fixed[,cols],model='fixed_AIG'),
                data.frame(primary[,cols],model='distributional_AIG'))
write.csv(second,file.path(out,'image2_comparison_data.csv'),row.names=FALSE)
offsets <- setNames(c(.14,-.14),model_levels)
second$y <- length(codes)+1L-match(second$attribute,codes)+unname(offsets[second$model])
second$model <- factor(second$model,levels=model_levels)
second$landscape <- factor(second$landscape,levels=c('high','low'),
 labels=c('High semi-natural habitat cover','Low semi-natural habitat cover'))
base_theme <- theme_classic(base_size=10,base_family='Helvetica')+
 theme(axis.title.y=element_blank(),axis.text=element_text(colour='#202020',size=9.5),
 axis.text.y=element_text(margin=margin(r=8)),axis.title.x=element_text(size=10,margin=margin(t=10)),
 axis.line=element_line(linewidth=.3,colour='#333333'),axis.ticks=element_line(linewidth=.3,colour='#333333'),
 axis.ticks.y=element_blank(),panel.grid.major.y=element_line(linewidth=.22,colour='#ECECEC'),
 strip.background=element_blank(),strip.text=element_text(size=10.5,face='bold',margin=margin(b=10)),
 legend.position='top',legend.justification='center',legend.title=element_blank(),
 legend.text=element_text(size=9.5),legend.key.width=grid::unit(21,'pt'),
 legend.spacing.x=grid::unit(10,'pt'),legend.margin=margin(0,0,8,0),
 panel.spacing.x=grid::unit(20,'pt'),plot.margin=margin(10,14,10,8))
p2 <- ggplot(second,aes(x=T90_median,y=y,colour=model,shape=model))+
 geom_errorbar(aes(xmin=T90_lower,xmax=T90_upper),orientation='y',width=.115,linewidth=.38)+
 geom_point(size=1.9,stroke=.55)+
 scale_x_log10(breaks=breaks_log(n=6),labels=label_number(accuracy=1,big.mark=','),
  expand=expansion(mult=c(.04,.06)))+
 scale_y_continuous(breaks=seq_along(codes),labels=rev(labels),limits=c(.5,length(codes)+.5),
  expand=expansion(mult=0))+
 scale_colour_manual(values=setNames(c('#9A9A9A','#000000'),model_levels),breaks=model_levels,
  labels=c('Fixed intact target','Distributional intact target'))+
 scale_shape_manual(values=setNames(c(1L,16L),model_levels),breaks=model_levels,
  labels=c('Fixed intact target','Distributional intact target'))+
 guides(colour=guide_legend(nrow=1,override.aes=list(size=2.1,linewidth=.45)),shape=guide_legend(nrow=1))+
 facet_wrap(~landscape,nrow=1)+base_theme+
 labs(x='Projected time to 90% of the intact target (years; log scale)')
export(p2,'image2_latest',10.2,7.5)

key <- function(x) paste(x$landscape,x$attribute,sep=':')
fixed_matched <- fixed[match(key(primary),key(fixed)),]
width_ratio <- (primary$T90_upper-primary$T90_lower)/(fixed_matched$T90_upper-fixed_matched$T90_lower)
stopifnot(identical(key(primary),key(fixed_matched)),identical(tools::md5sum(sources),hash_before))
cat('Two recovery-model comparison figures exported.\n')
