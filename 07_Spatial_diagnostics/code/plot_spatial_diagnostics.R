suppressPackageStartupMessages(library(ggplot2))
script <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=",commandArgs(FALSE))])
script <- gsub("~+~", " ", script, fixed=TRUE)
stopifnot(length(script)==1L)
root<-normalizePath(file.path(dirname(script),'..'),mustWork=TRUE)
tests<-read.csv(file.path(root,'results/Moran_all_permutation_tests.csv'))
plots<-read.csv(file.path(root,'inputs/plot_coordinates_matched.csv'))
edges<-read.csv(file.path(root,'inputs/neighbour_edges.csv'))
setup<-readRDS(file.path(root,'../01_Primary_recovery/inputs/setup.rds'))$base_setup
labels<-setup$labels;n<-nrow(plots);rad<-pi/180
theme_set(theme_classic(base_size=17,base_family='Helvetica'))
plot_data<-tests[tests$model=='landscape_target'&tests$permutation=='unrestricted',]
plot_data$label<-factor(plot_data$label,levels=rev(labels));plot_data$k<-factor(plot_data$k,levels=c(3,4,5,6),labels=c('k = 3','k = 4 (primary)','k = 5','k = 6'))
plot_data$flag<-ifelse(plot_data$q_BH_16<.05,'q < 0.05','q >= 0.05')
p<-ggplot(plot_data,aes(Morans_I,label))+
  geom_vline(xintercept=-1/(n-1),linetype=2,colour='#888888',linewidth=.3)+
  geom_errorbar(aes(xmin=null_lower95,xmax=null_upper95),orientation='y',width=.18,colour='#CCCCCC',linewidth=.8)+
  geom_point(aes(shape=flag),size=2.5,colour='black')+scale_shape_manual(values=c('q < 0.05'=17,'q >= 0.05'=16))+
  facet_wrap(~k,ncol=2)+labs(x="Residual Moran's I",y=NULL,shape=NULL)+
  theme(strip.background=element_blank(),strip.text=element_text(face='bold'),legend.position='none',axis.text=element_text(colour='black'),panel.spacing=grid::unit(.8,'lines'))
savefig<-function(p,name,width,height){ggsave(file.path(root,'figures',paste0(name,'.png')),p,width=width,height=height,dpi=450,bg='white');
  ggsave(file.path(root,'figures',paste0(name,'.pdf')),p,width=width,height=height,device=grDevices::pdf,useDingbats=FALSE)}
savefig(p,'Supplementary_Fig_20',11,10)
if ('--supp-only' %in% commandArgs(trailingOnly=TRUE)) quit(save='no')
theme_set(theme_classic(base_size=10,base_family='Helvetica'))
ge<-edges[edges$k==4,];ia<-match(ge$from,plots$plot_id);ib<-match(ge$to,plots$plot_id)
ge$x<-plots$longitude[ia];ge$y<-plots$latitude[ia];ge$xend<-plots$longitude[ib];ge$yend<-plots$latitude[ib]
p<-ggplot()+geom_segment(data=ge,aes(x=x,y=y,xend=xend,yend=yend),colour='#CCCCCC',linewidth=.35)+
  geom_point(data=plots,aes(longitude,latitude,shape=landscape),size=2)+scale_shape_manual(values=c(high=16,low=1),labels=c(high='High cover',low='Low cover'))+
  coord_fixed(ratio=1/cos(mean(plots$latitude)*rad))+labs(x='Longitude (degrees E)',y='Latitude (degrees N)',shape=NULL,
    caption='Symmetrized 4-nearest-neighbour graph; distance calculated on the sphere.')+theme(legend.position='top',plot.caption=element_text(size=8))
savefig(p,'Primary_spatial_neighbour_graph',6.5,6.5)
