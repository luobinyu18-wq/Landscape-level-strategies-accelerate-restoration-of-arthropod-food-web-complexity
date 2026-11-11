

suppressPackageStartupMessages({library(ggplot2); library(gridExtra); library(grid)})
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
model_dir <- normalizePath(args[1]); out_dir <- args[2]
for (d in c('figures','figure_data','results')) dir.create(file.path(out_dir,d),recursive=TRUE,showWarnings=FALSE)
paths <- c(file.path(model_dir,'figure_data/posterior_figure_values.csv'),
           file.path(model_dir,'figure_data/trajectory_figure_values.csv'),
           file.path(model_dir,'inputs/restored_model_inputs.csv'),
           file.path(model_dir,'figure_data/trajectory_annotation_positions.csv'))
hashes <- tools::md5sum(paths)
summaries <- read.csv(paths[1],stringsAsFactors=FALSE)
trajectories <- read.csv(paths[2],stringsAsFactors=FALSE)
obs <- read.csv(paths[3],stringsAsFactors=FALSE)
annotations <- read.csv(paths[4],stringsAsFactors=FALSE)
mapping <- read.csv(file.path(model_dir,'figure_data/attribute_mapping.csv'),stringsAsFactors=FALSE)
group_levels <- c('Total energy flux','Function channel','Web structure','Robustness')
legend_levels <- c('Total energy flux','Function channel','Robustness','Web structure')
group_colors <- c('Function channel'='purple','Total energy flux'='#006600','Web structure'='black','Robustness'='sienna')
stopifnot(nrow(obs)==800, length(unique(obs$plot_id))==50,
          !anyDuplicated(obs[c('plot_id','attribute')]),
          all(table(obs$plot_id)==16),all(is.finite(obs$response)),all(obs$age>=1))
targets <- subset(summaries,metric=='target',select=c(landscape,code,U_median))
stopifnot(nrow(targets)==32,!anyDuplicated(targets[c('landscape','code')]))
obs$input_row <- seq_len(nrow(obs))
obs <- merge(obs,targets,by.x=c('landscape','attribute'),by.y=c('landscape','code'),all.x=TRUE,sort=FALSE)
names(obs)[names(obs)=='attribute'] <- 'code'
obs <- merge(obs,mapping,by='code',all.x=TRUE,sort=FALSE)
obs <- obs[order(obs$input_row),]
stopifnot(nrow(obs)==800,all(is.finite(obs$U_median)),all(obs$U_median>0),!anyNA(obs$group))



obs$observed_recovery <- 100*obs$response/obs$U_median
obs$display_basis <- 'observed input response / posterior median intact target * 100; no county adjustment; no age jitter'
for (nm in c('summaries','trajectories','obs','annotations')) {
  d <- get(nm); d$group <- factor(d$group,levels=group_levels); assign(nm,d)
}
limits <- aggregate(observed_recovery~group,obs,max)
limits$upper <- 100
limits$lower <- 0
limits$display_upper <- 105
limits$display_lower <- -5


display_positions <- data.frame(
  landscape=rep(c('high','low'),each=16),
  code=rep(c('D','F','C','J','H','B','I','P','Q','O','K','E','G','N','R','M'),2),
  point_age=c(34,24,26,20,16,12,8,6,8,8,8,8,6,14,4,7,
              80,80,92,68,100,106,66,20,20,20,20,20,20,20,20,20),
  text_x=c(47,47,43,43,43,43,43,47,47,47,47,47,47,40,40,40,
           45,45,70,44,45,66,34,62,62,62,62,62,51,67,67,67),
  text_y=c(75,55,82,68,54,40,26,80,67,54,41,28,14,62,80,43,
           81,16,23,10,84,96,72,54,45,36,27,18,8,30,66,48),
  stringsAsFactors=FALSE)
display_key<-paste(display_positions$landscape,display_positions$code)
ann_key<-paste(annotations$landscape,annotations$code)
stopifnot(!anyDuplicated(display_key),setequal(display_key,ann_key))
idx<-match(ann_key,display_key)
for(nm in c('point_age','text_x','text_y')) annotations[[nm]]<-display_positions[[nm]][idx]
curve_key<-paste(trajectories$landscape,trajectories$code,trajectories$age)
annotations$point_y<-trajectories$recovery[match(
  paste(annotations$landscape,annotations$code,annotations$point_age),curve_key)]
stopifnot(all(is.finite(annotations$point_y)))
annotations$label[annotations$code=='E']<-'Canopy interactions'
annotations$label[annotations$code=='G']<-'Ground-active\ninteractions'
annotations$label[annotations$code=='G' & annotations$landscape=='low']<-'Ground-active interactions'
annotations$hjust<-0
annotations$end_x<-annotations$text_x-3
annotations$end_y<-annotations$text_y
annotations$leader<-TRUE


overflow<-subset(obs,observed_recovery>100)
overflow$boundary_marker_y<-103.2
text_size <- 16
axis_title_size <- 16.5
base_theme <- function() theme_minimal()+theme(
  plot.title=element_blank(),panel.border=element_rect(color='black',fill=NA,linewidth=.45),
  axis.title=element_text(size=axis_title_size,color='black',face='plain'),
  axis.text=element_text(size=text_size,color='black',face='plain'),
  axis.text.x=element_text(size=text_size,color='black',face='plain',angle=0,hjust=.5),
  axis.text.y=element_text(size=text_size,color='black',face='plain'),
  axis.ticks=element_line(color='black',linewidth=.5),legend.position='none',
  strip.text=element_text(size=text_size,color='black'),
  plot.margin=margin(t=5,r=8,b=15,l=8,unit='pt'),
  plot.tag=element_text(size=20,face='plain',color='black'),plot.tag.position='topleft')




makeContent.label_leader <- function(x) {
  children <- list()
  for(i in seq_len(nrow(x$data))) {
    d <- x$data[i,]
    p <- c(convertX(unit(d$x,'npc'),'in',valueOnly=TRUE),
           convertY(unit(d$y,'npc'),'in',valueOnly=TRUE))
    tx <- convertX(unit(d$xend,'npc'),'in',valueOnly=TRUE)
    ty <- convertY(unit(d$yend,'npc'),'in',valueOnly=TRUE)
    text <- textGrob(d$label,gp=gpar(fontsize=4.0*ggplot2::.pt,lineheight=.95))
    pad_x <- convertWidth(unit(.10,'lines'),'in',valueOnly=TRUE)
    pad_y <- convertHeight(unit(.10,'lines'),'in',valueOnly=TRUE)
    w <- convertWidth(grobWidth(text),'in',valueOnly=TRUE)
    h <- convertHeight(grobHeight(text),'in',valueOnly=TRUE)
    centre <- c(tx+w/2,ty)
    half <- c(w/2+pad_x,h/2+pad_y)
    toward_anchor <- p-centre
    scale <- min(half/pmax(abs(toward_anchor),1e-12))
    if(!is.finite(scale)||scale>=1) next
    
    
    edge <- if(p[1] < tx-pad_x) c(tx-pad_x,ty) else centre+scale*toward_anchor
    direction <- (edge-p)/sqrt(sum((edge-p)^2))
    tip <- edge-.012*direction
    terminal_length <- min(.085,sqrt(sum((tip-p)^2)))
    terminal_start <- tip-terminal_length*direction
    children[[length(children)+1L]] <- segmentsGrob(
      x0=unit(p[1],'in'),y0=unit(p[2],'in'),
      x1=unit(terminal_start[1],'in'),y1=unit(terminal_start[2],'in'),
      gp=gpar(col='#EF3B2C',lwd=.32*ggplot2::.pt,lty='dotted',lineend='round'))
    children[[length(children)+1L]] <- segmentsGrob(
      x0=unit(terminal_start[1],'in'),y0=unit(terminal_start[2],'in'),
      x1=unit(tip[1],'in'),y1=unit(tip[2],'in'),
      arrow=arrow(length=unit(.065,'in'),type='closed'),
      gp=gpar(col='#EF3B2C',fill='#EF3B2C',lwd=.32*ggplot2::.pt,lty='solid',lineend='round'))
  }
  setChildren(x,do.call(gList,children))
}
GeomLabelLeader <- ggproto('GeomLabelLeader',Geom,
  required_aes=c('x','y','xend','yend','label'),
  draw_key=draw_key_blank,
  draw_panel=function(data,panel_params,coord) {
    gTree(data=coord$transform(data,panel_params),cl='label_leader')
  })
geom_label_leader <- function(data,mapping) layer(
  data=data,mapping=mapping,stat='identity',geom=GeomLabelLeader,
  position='identity',inherit.aes=FALSE,show.legend=FALSE,params=list())
trajectory_plot <- function(land,tag) {
  d<-subset(trajectories,landscape==land); o<-subset(obs,landscape==land)
  visible_o<-subset(o,observed_recovery<=100)
  an<-subset(annotations,landscape==land)
  p<-ggplot(d,aes(age,recovery,color=group,group=attribute))+
    geom_blank(data=limits,inherit.aes=FALSE,aes(x=0,y=upper))+
    geom_blank(data=limits,inherit.aes=FALSE,aes(x=0,y=lower))+
    geom_hline(yintercept=90,linetype='dashed',color='gray')+
    geom_vline(xintercept=c(20,50),linetype='dashed',color='gray')+
    geom_point(data=visible_o,inherit.aes=FALSE,aes(age,observed_recovery,color=group),
               size=1.05,alpha=.4,shape=16)+
    geom_line(linewidth=.8)+scale_color_manual(values=group_colors)+
    facet_wrap(~group,ncol=2,scales='fixed')+
    scale_x_continuous(breaks=seq(0,120,20))+
    scale_y_continuous(breaks=seq(0,100,20),expand=expansion(mult=0))+
    coord_cartesian(xlim=c(0,120),ylim=c(-5,105),clip='on')+
    labs(x='Time (y)',y='Relative recovery (%)',tag=tag)+base_theme()+
    theme(panel.spacing.x=unit(.08,'in'),panel.spacing.y=unit(.13,'in'),
          strip.text=element_text(size=16.5),
          plot.margin=margin(t=4,r=7,b=12,l=7,unit='pt'))+
    geom_label_leader(data=an[an$leader,],
      mapping=aes(x=point_age,y=point_y,xend=text_x,yend=text_y,label=label))+
    geom_point(data=an,inherit.aes=FALSE,aes(x=point_age,y=point_y),
      shape=1,color='#EF3B2C',size=1.65,stroke=.35)+
    geom_text(data=an,inherit.aes=FALSE,aes(x=text_x,y=text_y,label=label,hjust=hjust),
      color='black',size=4.0,lineheight=.95)+
    geom_point(data=subset(overflow,landscape==land),inherit.aes=FALSE,
      aes(age,boundary_marker_y,color=group),shape=24,fill='white',size=1.65,stroke=.35)
  built<-ggplot_build(p)
  points<-built$data[[5]]
  stopifnot(nrow(points)==nrow(visible_o),all(is.finite(points$x)),all(is.finite(points$y)),
            nrow(visible_o)+sum(overflow$landscape==land)==nrow(o),
            isTRUE(all.equal(sort(points$y),sort(visible_o$observed_recovery),check.attributes=FALSE)),
            all(vapply(built$layout$panel_params,function(x)
              isTRUE(all.equal(x$y.range,c(-5,105))),logical(1))))
  p
}
baseline_plot <- function(land,tag) {
  d<-subset(summaries,landscape==land & metric=='initial')
  p<-ggplot(d,aes(x=reorder(attribute,-median),y=median,color=group))+
    geom_point(size=6)+geom_errorbar(aes(ymin=lower,ymax=upper),width=0,linewidth=1)+
    scale_color_manual(values=group_colors)+
    scale_x_discrete(labels=function(x) {
      x[x=='Canopy food web interaction']<-'Canopy interactions'
      x[x=='Ground-active food web interaction']<-'Ground-active interactions';x})+
    labs(x=NULL,y='Relative recovery (%)',tag=tag)+base_theme()+
    theme(plot.margin=margin(t=20,r=7,b=15,l=7,unit='pt'),
          axis.text.x=element_text(size=text_size,color='black',face='plain',angle=45,hjust=1,vjust=1))+
    coord_cartesian(ylim=c(0,100))
  built<-ggplot_build(p)$data
  stopifnot(nrow(built[[1]])==16,nrow(built[[2]])==16,
            isTRUE(all.equal(built[[1]]$y,d$median,check.attributes=FALSE)),
            isTRUE(all.equal(built[[2]]$ymin,d$lower,check.attributes=FALSE)),
            isTRUE(all.equal(built[[2]]$ymax,d$upper,check.attributes=FALSE)))
  p
}
legend_plot<-ggplot(data.frame(g=factor(legend_levels,levels=legend_levels),x=1:4,y=1),aes(x,y,color=g))+
  geom_point(size=5)+scale_color_manual(values=group_colors,breaks=legend_levels)+labs(color=NULL)+theme_void()+
  theme(legend.position='top',legend.text=element_text(size=15,color='black'),
        legend.key.width=unit(.22,'in'),legend.spacing.x=unit(.06,'in'))
gg<-ggplotGrob(legend_plot);idx<-which(vapply(gg$grobs,function(x)x$name,character(1))=='guide-box')
legend_grob<-gg$grobs[[idx[1]]]
header<-arrangeGrob(textGrob('High semi-natural habitat cover',gp=gpar(fontsize=19)),
                    textGrob('Low semi-natural habitat cover',gp=gpar(fontsize=19)),ncol=2)


align_plot_borders<-function(top,bottom) {
  grobs<-lapply(list(top,bottom),ggplotGrob)
  edges<-lapply(grobs,function(g) {
    panels<-g$layout[grepl('^panel',g$layout$name),]
    c(left=min(panels$l),right=max(panels$r))
  })
  left<-lapply(seq_along(grobs),function(i)
    sum(grobs[[i]]$widths[seq_len(edges[[i]]['left']-1)]))
  right<-lapply(seq_along(grobs),function(i)
    sum(grobs[[i]]$widths[seq.int(edges[[i]]['right']+1,length(grobs[[i]]$widths))]))
  common_left<-unit.pmax(left[[1]],left[[2]])
  common_right<-unit.pmax(right[[1]],right[[2]])
  for(i in seq_along(grobs)) {
    n<-length(grobs[[i]]$widths)
    grobs[[i]]$widths[1]<-grobs[[i]]$widths[1]+common_left-left[[i]]
    grobs[[i]]$widths[n]<-grobs[[i]]$widths[n]+common_right-right[[i]]
  }
  grobs
}
high_plots<-align_plot_borders(trajectory_plot('high','a'),baseline_plot('high','c'))
low_plots<-align_plot_borders(trajectory_plot('low','b'),baseline_plot('low','d'))
shift_grob<-function(g,y) grobTree(g,
  vp=viewport(y=unit(.5,'npc')+unit(y,'bigpts')))
fig<-arrangeGrob(shift_grob(legend_grob,-14),shift_grob(header,-14),
  arrangeGrob(high_plots[[1]],low_plots[[1]],ncol=2),
  shift_grob(arrangeGrob(high_plots[[2]],low_plots[[2]],ncol=2),30),
  ncol=1,heights=c(.4,.4,6.6,6.2))
for(ext in c('pdf','png')) {
  path<-file.path(out_dir,'figures',paste0('Figure_3.',ext))
  if(ext=='pdf')ggsave(path,fig,width=17,height=13.6,units='in',device='pdf',useDingbats=FALSE,bg='white')
  else ggsave(path,fig,width=17,height=13.6,units='in',dpi=300,bg='white')
}
write.csv(obs,file.path(out_dir,'figure_data/restored_plot_observations.csv'),row.names=FALSE)
write.csv(limits,file.path(out_dir,'figure_data/display_axis_limits.csv'),row.names=FALSE)
write.csv(annotations,file.path(out_dir,'figure_data/display_annotation_positions.csv'),row.names=FALSE)
write.csv(overflow,file.path(out_dir,'figure_data/above_axis_observations.csv'),row.names=FALSE)
write.csv(subset(summaries,metric=='initial'),file.path(out_dir,'figure_data/baseline_posterior.csv'),row.names=FALSE)
write.csv(trajectories,file.path(out_dir,'figure_data/trajectories_displayed.csv'),row.names=FALSE)
audit<-data.frame(check=c('unique restored plots','observations total','high cover plots','low cover plots',
                         'high cover observations','low cover observations','observations above 100 percent',
                         'observed maximum age high','observed maximum age low'),
                  value=c(length(unique(obs$plot_id)),nrow(obs),length(unique(subset(obs,landscape=='high')$plot_id)),
                          length(unique(subset(obs,landscape=='low')$plot_id)),sum(obs$landscape=='high'),
                          sum(obs$landscape=='low'),sum(obs$observed_recovery>100),
                          max(subset(obs,landscape=='high')$age),max(subset(obs,landscape=='low')$age)))
stopifnot(identical(tools::md5sum(paths),hashes))
print(audit)
cat('Figure 3 with raw observations exported without model refitting.\n')
