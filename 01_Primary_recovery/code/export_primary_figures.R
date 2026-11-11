





suppressPackageStartupMessages({library(rstan); library(ggplot2); library(gridExtra); library(grid)})
options(warn=1)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 1:2)
model_dir <- normalizePath(args[1])
out_dir <- if(length(args)==2)args[2] else model_dir
for (d in c('', 'figures', 'figure_data')) dir.create(file.path(out_dir, d), recursive=TRUE, showWarnings=FALSE)
fit_path <- file.path(model_dir, 'fits/distributional_AIG.rds')
setup_path <- file.path(model_dir, 'inputs/setup.rds')
source_hashes <- tools::md5sum(c(fit_path, setup_path))
full_setup <- readRDS(setup_path)
setup <- full_setup$base_setup
draws <- as.matrix(readRDS(fit_path)$fit)
mapping <- data.frame(
  code=c('B','C','D','E','F','G','H','I','J','K','M','N','O','P','Q','R'),
  attribute=c('Pollination','Herbivory control','Canopy energy flux',
    'Canopy food web interaction','Ground-active energy flux','Ground-active food web interaction',
    'Decomposition','Fungal channel','Bacterial channel','SCC size','ES','AS',
    'Directed connectance','Modularity','Nestedness','AUC'),
  group=c('Function channel','Function channel','Total energy flux','Web structure',
    'Total energy flux','Web structure','Function channel','Function channel','Function channel',
    'Web structure','Robustness','Robustness','Web structure','Web structure','Web structure','Robustness'))
stopifnot(identical(setup$codes, mapping$code))
group_levels <- c('Total energy flux','Function channel','Web structure','Robustness')
legend_levels <- c('Total energy flux','Function channel','Robustness','Web structure')
group_colors <- c('Function channel'='purple','Total energy flux'='#006600',
                  'Web structure'='black','Robustness'='sienna')
text_size <- 15
theme_black_plain <- function() theme_minimal() + theme(
  plot.title=element_blank(), panel.border=element_rect(color='black',fill=NA,linewidth=.3),
  axis.title=element_text(size=text_size,color='black',face='plain'),
  axis.text.x=element_text(size=text_size,color='black',angle=45,hjust=1,vjust=1),
  axis.text.y=element_text(size=text_size,color='black'),
  axis.ticks.x=element_line(color='black',linewidth=.5),
  axis.ticks.y=element_line(color='black',linewidth=.5), legend.position='none',
  strip.text=element_text(size=text_size,color='black'),
  plot.margin=margin(t=5,r=8,b=15,l=8,unit='pt'),
  plot.tag=element_text(size=20,face='plain',color='black'),plot.tag.position='topleft')
q3 <- function(x) c(median=median(x),lower=unname(quantile(x,.025)),upper=unname(quantile(x,.975)))
summarize_group <- function(g) {
  landscape <- c('high','low')[g]
  Udraws <- draws[,sprintf('U[%d,%d]',g,1:16),drop=FALSE]
  c0 <- as.numeric(setup$data$c[g,]); Umed <- apply(Udraws,2,median)
  b <- draws[,sprintf('b[%d,%d]',g,1:16)]
  stopifnot(all(is.finite(b)),all(b>0),all(sweep(Udraws,2,c0,'-')>0))
  medians <- apply(b,2,median)
  tab <- do.call(rbind,lapply(1:16,function(j) {
    U <- Udraws[,j]; a <- U-c0[j]
    r30 <- c0[j]+a*(-expm1(-30*b[,j]))
    r50 <- c0[j]+a*(-expm1(-50*b[,j]))
    r20 <- c0[j]+a*(-expm1(-20*b[,j]))
    vals <- list(initial=100*c0[j]/U,recovery30=100*r30/U,change30=100*(r30-c0[j])/U,
                 recovery50=100*r50/U,change50=100*(r50-c0[j])/U,
                 t90=pmax(0,log(a/(.1*U))/b[,j]),b=b[,j],recovery20=100*r20/U,
                 raw_initial=rep(c0[j],nrow(b)),raw_recovery30=r30,
                 raw_recovery50=r50,raw_recovery20=r20,
                 raw_change30=r30-c0[j],raw_change50=r50-c0[j],target=U)
    do.call(rbind,lapply(names(vals),function(metric) {
      z <- q3(vals[[metric]])
      data.frame(landscape=landscape,mapping[j,],metric=metric,
                 median=z['median'],lower=z['lower'],upper=z['upper'],
                 c=c0[j],U_median=Umed[j],estimand='typical_county_u_zero; recovery_percent_relative_to_draw_specific_U',row.names=NULL)
    }))
  }))
  traj <- do.call(rbind,lapply(1:16,function(j) do.call(rbind,lapply(0:120,function(tt) {
    U <- Udraws[,j]
    raw <- c0[j]+(U-c0[j])*(-expm1(-b[,j]*tt))
    value <- q3(100*raw/U)
    data.frame(landscape=landscape,mapping[j,],age=tt,
      recovery=value['median'],lower=value['lower'],upper=value['upper'],raw_recovery_median=median(raw),
      b_median=medians[j],c=c0[j],U_median=Umed[j],
      estimand='typical_county_u_zero; recovery_percent_relative_to_draw_specific_U',row.names=NULL)
  }))))
  tab$group <- factor(tab$group,levels=group_levels)
  traj$group <- factor(traj$group,levels=group_levels)
  list(summary=tab,trajectory=traj,b_median=medians,c=c0,U_median=Umed)
}
high <- summarize_group(1); low <- summarize_group(2)
summary_table <- rbind(high$summary,low$summary)
trajectory_table <- rbind(high$trajectory,low$trajectory)
reference <- read.csv(file.path(model_dir,'results/recovery_summary.csv'))
reference <- reference[reference$model=='landscape_target',]
for (i in seq_len(nrow(reference))) for (metric in c('t90','b')) {
  z <- summary_table[summary_table$landscape==reference$landscape[i]&
                    summary_table$code==reference$attribute[i]&summary_table$metric==metric,]
  cols <- if(metric=='t90') paste0('T90_',c('median','lower','upper')) else paste0('lambda_',c('median','lower','upper'))
  stopifnot(nrow(z)==1,isTRUE(all.equal(as.numeric(z[1,c('median','lower','upper')]),
                                      as.numeric(reference[i,cols]),tolerance=1e-10)))
}
write.csv(summary_table,file.path(out_dir,'figure_data/posterior_figure_values.csv'),row.names=FALSE)
write.csv(trajectory_table,file.path(out_dir,'figure_data/trajectory_figure_values.csv'),row.names=FALSE)
write.csv(mapping,file.path(out_dir,'figure_data/attribute_mapping.csv'),row.names=FALSE)
ratios <- do.call(rbind,lapply(1:16,function(j) {
  z<-q3(draws[,sprintf('b[1,%d]',j)]/draws[,sprintf('b[2,%d]',j)])
  data.frame(mapping[j,],median=z['median'],lower=z['lower'],upper=z['upper'],row.names=NULL)
}))
write.csv(ratios,file.path(out_dir,'figure_data/paired_high_low_rate_ratios.csv'),row.names=FALSE)
point_plot <- function(result,metric,y_label,tag,limits=NULL) {
  d <- result$summary[result$summary$metric==metric,,drop=FALSE]
  p <- ggplot(d,aes(x=reorder(attribute,-median),y=median,color=group))+
    geom_point(size=5)+geom_errorbar(aes(ymin=lower,ymax=upper),width=0,linewidth=1)+
    scale_color_manual(values=group_colors)+
    scale_x_discrete(labels=function(x) {
      x[x=='Canopy food web interaction'] <- 'Canopy interactions'
      x[x=='Ground-active food web interaction'] <- 'Ground-active interactions'
      x
    })+labs(x=NULL,y=y_label,tag=tag)+theme_black_plain()+
    theme(plot.margin=margin(t=20,r=8,b=15,l=70,unit='pt'),
          axis.text.x=element_text(size=13,color='black',angle=45,hjust=1,vjust=1),
          axis.title.y=element_text(size=13,color='black'))
  if(!is.null(limits)) p <- p+coord_cartesian(ylim=limits)
  built <- ggplot_build(p)$data
  stopifnot(nrow(built[[1]])==16,nrow(built[[2]])==16,
            all(is.finite(built[[2]]$ymin)),all(is.finite(built[[2]]$ymax)),
            isTRUE(all.equal(built[[1]]$y,d$median,check.attributes=FALSE)),
            isTRUE(all.equal(built[[2]]$ymin,d$lower,check.attributes=FALSE)),
            isTRUE(all.equal(built[[2]]$ymax,d$upper,check.attributes=FALSE)))
  p
}
annotation_spec <- function(landscape) {
  if(landscape=='high') data.frame(
    code=c('F','D','C','J','H','B','I','P','Q','O','K','E','G','N','R','M'),
    point_age=c(24,34,26,20,16,12,8,6,8,8,8,8,6,14,4,7),
    text_x=c(35,43,38,38,38,38,38,31,31,31,31,31,31,30,23,25),
    text_y=c(59,76,86,72,58,44,28,91,78,65,52,35,19,89,76,57),hjust=0)
  else data.frame(
    code=c('D','F','B','H','I','C','J','P','Q','O','K','E','G','R','N','M'),
    point_age=c(100,100,106,100,84,92,68,24,50,46,65,25,18,18,36,52),
    text_x=c(38,40,62,42,15,76,42,23,75,31,79,25,36,29,60,78),
    text_y=c(79,15,95,83,70,26,10,83,72,44,57,28,10,73,47,62),hjust=0)
}
trajectory_annotation_data <- function(result,landscape) {
  an<-annotation_spec(landscape); m<-match(an$code,mapping$code)
  an$group<-factor(mapping$group[m],levels=group_levels);an$label<-mapping$attribute[m]
  an$label[an$code=='G']<-'Ground-active\nfood web interaction'
  an$leader<-!(landscape=='low'&an$code%in%c('D','F'))
  an$point_y<-vapply(seq_len(nrow(an)),function(i) {
    z<-result$trajectory[result$trajectory$code==an$code[i]&result$trajectory$age==an$point_age[i],]
    stopifnot(nrow(z)==1);z$recovery
  },numeric(1))
  an$end_x<-an$text_x-1;an$end_y<-an$text_y+ifelse(grepl('\n',an$label),2,0)
  an
}
write.csv(rbind(transform(trajectory_annotation_data(high,'high'),landscape='high'),
                transform(trajectory_annotation_data(low,'low'),landscape='low')),
          file.path(out_dir,'figure_data/trajectory_annotation_positions.csv'),row.names=FALSE)
legend_plot<-ggplot(data.frame(g=factor(legend_levels,levels=legend_levels),x=1:4,y=1),aes(x,y,color=g))+
  geom_point(size=5)+scale_color_manual(values=group_colors,breaks=legend_levels)+labs(color=NULL)+theme_void()+
  theme(legend.position='top',legend.text=element_text(size=15,color='black'),
        legend.key.width=unit(.22,'in'),legend.spacing.x=unit(.06,'in'))
gg<-ggplotGrob(legend_plot);idx<-which(vapply(gg$grobs,function(x)x$name,character(1))=='guide-box')
legend_grob<-gg$grobs[[idx[1]]]
rate_limit<-c(0,max(.3,max(subset(summary_table,metric=='b')$upper)*1.05))
panels<-list(
  point_plot(high,'recovery30','Relative recovery\n(at 30 years, %)','a',c(0,100)),
  point_plot(low,'recovery30','Relative recovery\n(at 30 years, %)','b',c(0,100)),
  point_plot(high,'change30','Change in recovery\n(30y - 0y, pp)','c',c(0,100)),
  point_plot(low,'change30','Change in recovery\n(30y - 0y, pp)','d',c(0,100)),
  point_plot(high,'t90','Time to 90% recovery (y)','e'),
  point_plot(low,'t90','Time to 90% recovery (y)','f'),
  point_plot(high,'b',bquote('Recovery rate '*lambda*' (year'^{-1}*')'),'g',rate_limit),
  point_plot(low,'b',bquote('Recovery rate '*lambda*' (year'^{-1}*')'),'h',rate_limit))


panel_header <- function(plot,label) {
  g <- ggplotGrob(plot)
  panel <- g$layout[grepl('^panel',g$layout$name),]
  h <- gtable::gtable(widths=g$widths,heights=unit(1,'null'))
  gtable::gtable_add_grob(h,textGrob(label,gp=gpar(fontsize=17)),
                        t=1,l=min(panel$l),r=max(panel$r),clip='off')
}
header<-arrangeGrob(panel_header(panels[[1]],'High semi-natural habitat cover'),
                    panel_header(panels[[2]],'Low semi-natural habitat cover'),ncol=2)
place_grob <- function(g, left, top, width, height) {
  g$name <- sprintf('placed_%.3f_%.3f',left,top)
  editGrob(g, vp=viewport(x=unit(left+width/2,'bigpts'),
                         y=unit(1440-top-height/2,'bigpts'),
                         width=unit(width,'bigpts'),height=unit(height,'bigpts')))
}
row_top_pt <- c(57.6,368.2,679.8,990.4)
placed_panels <- lapply(seq_along(panels),function(i) {
  place_grob(ggplotGrob(panels[[i]]),left=((i-1)%%2)*468,
             top=row_top_pt[(i+1)%/%2],width=468,height=345.6)
})
fig4 <- do.call(grobTree,c(list(
  place_grob(legend_grob,0,27.11,936,28.8),
  place_grob(header,0,58.176,936,28.8)),placed_panels))
exports<-list(Figure_4=list(g=fig4,width=13,height=20))
for(nm in names(exports)) {
  z<-exports[[nm]]
  ggsave(file.path(out_dir,'figures',paste0(nm,'.pdf')),plot=z$g,width=z$width,height=z$height,
         units='in',limitsize=FALSE,device='pdf',useDingbats=FALSE,bg='white')
  ggsave(file.path(out_dir,'figures',paste0(nm,'.png')),plot=z$g,width=z$width,height=z$height,
         units='in',limitsize=FALSE,dpi=300,bg='white')
}

stopifnot(identical(tools::md5sum(names(source_hashes)),source_hashes))
cat('Landscape-specific AIG Figure 4 and figure data exported:',normalizePath(out_dir),'\n')

