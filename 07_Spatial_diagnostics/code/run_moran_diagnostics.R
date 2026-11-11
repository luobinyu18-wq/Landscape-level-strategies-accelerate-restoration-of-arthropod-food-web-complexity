suppressPackageStartupMessages({library(rstan);library(ggplot2);library(jsonlite);library(ape)})
script <- sub("^--file=", "", commandArgs(FALSE)[grepl("^--file=",commandArgs(FALSE))])
script <- gsub("~+~", " ", script, fixed=TRUE)
stopifnot(length(script)==1L)
root <- normalizePath(file.path(dirname(script),'..'),mustWork=TRUE)
source_path <- file.path(root,'inputs/plot_coordinates.csv')
primary_root <- normalizePath(file.path(root,'..','01_Primary_recovery'),mustWork=TRUE)
fit_path <- file.path(primary_root,'fits/distributional_AIG.rds')
source_files <- c(source_path,file.path(primary_root,c('inputs/restored_plot_metadata.csv','inputs/setup.rds','results/conditional_residuals.csv')),fit_path)
source_hashes <- tools::md5sum(source_files)
for(nm in c('inputs','results','figures')) dir.create(file.path(root,nm),showWarnings=FALSE)
original_hash <- tools::md5sum(source_path)
raw <- read.csv(source_path,stringsAsFactors=FALSE)
stopifnot(identical(names(raw),c('plot_id','longitude','latitude')))
raw$plot_id <- trimws(raw$plot_id)
stopifnot(!anyDuplicated(raw$plot_id))
coords <- raw
plots <- read.csv(file.path(primary_root,'inputs/restored_plot_metadata.csv'))
ix <- match(plots$plot_id,coords$plot_id);stopifnot(!anyNA(ix),nrow(plots)==50)
plots <- cbind(plots,coords[ix,c('longitude','latitude')])
stopifnot(all(is.finite(as.matrix(plots[c('longitude','latitude')]))),
          all(plots$longitude>98 & plots$longitude<103),all(plots$latitude>32 & plots$latitude<37),
          !anyDuplicated(plots[c('longitude','latitude')]))
write.csv(plots,file.path(root,'inputs/plot_coordinates_matched.csv'),row.names=FALSE)
source_info <- list(coordinate_file=source_path,coordinate_format='CSV',coordinate_md5=unname(original_hash),
  coordinate_units='decimal degrees, geographic longitude/latitude; source does not name a geodetic datum',
  plot_mapping_md5=unname(tools::md5sum(file.path(primary_root,'inputs/restored_plot_metadata.csv'))),
  residual_source=file.path(primary_root,'results/conditional_residuals.csv'),primary_fit=fit_path)
write_json(source_info,file.path(root,'inputs/source_manifest.json'),pretty=TRUE,auto_unbox=TRUE)


n <- nrow(plots);rad <- pi/180; lon<-plots$longitude*rad;lat<-plots$latitude*rad
aa <- sin(outer(lat,lat,'-')/2)^2 + outer(cos(lat),cos(lat))*sin(outer(lon,lon,'-')/2)^2
distance <- 2*6371.0088*asin(sqrt(pmin(pmax(aa,0),1)));diag(distance)<-0
dimnames(distance)<-list(plots$plot_id,plots$plot_id)

cosine <- outer(sin(lat),sin(lat))+outer(cos(lat),cos(lat))*cos(outer(lon,lon,'-'))
dc <- 6371.0088*acos(pmin(pmax(cosine,-1),1))
stopifnot(max(abs(distance[upper.tri(distance)]-dc[upper.tri(dc)]))<1e-5)
write.csv(distance,file.path(root,'inputs/great_circle_distances_km.csv'))
components <- function(a){
  group<-integer(nrow(a)); ng<-0L
  for(i in seq_len(nrow(a)))if(group[i]==0){ng<-ng+1L;queue<-i;group[i]<-ng
    while(length(queue)){v<-queue[1];queue<-queue[-1];nb<-which(a[v,]&group==0);group[nb]<-ng;queue<-c(queue,nb)}}
  group
}
weights<-list();graph_rows<-edge_rows<-list()
for(k in c(4,3,5,6)){
  dd<-distance;diag(dd)<-Inf
  cutoff<-apply(dd,1,function(x)sort(x)[k])
  
  directed<-sweep(dd,1,cutoff+1e-9,'<=');adj<-directed|t(directed);diag(adj)<-FALSE
  deg<-rowSums(adj);stopifnot(all(deg>=k))
  w<-adj/deg;stopifnot(all(abs(rowSums(w)-1)<1e-12));weights[[as.character(k)]]<-w
  inds<-which(adj & upper.tri(adj),arr.ind=TRUE)
  ed<-data.frame(k=k,from=plots$plot_id[inds[,1]],to=plots$plot_id[inds[,2]],
    distance_km=distance[inds],cross_county=plots$county[inds[,1]]!=plots$county[inds[,2]])
  gr<-components(adj)
  graph_rows[[as.character(k)]]<-data.frame(k=k,n=n,edges=nrow(ed),components=max(gr),
    degree_min=min(deg),degree_max=max(deg),degree_mean=mean(deg),
    edge_km_min=min(ed$distance_km),edge_km_median=median(ed$distance_km),edge_km_q95=unname(quantile(ed$distance_km,.95)),
    edge_km_max=max(ed$distance_km),cross_county_edges=sum(ed$cross_county),
    extra_directed_ties=sum(rowSums(directed)-k))
  edge_rows[[as.character(k)]]<-ed
  write.csv(w,file.path(root,'inputs',paste0('weights_k',k,'.csv')))
}
graphs<-do.call(rbind,graph_rows);edges<-do.call(rbind,edge_rows)
write.csv(graphs,file.path(root,'results/spatial_graph_summary.csv'),row.names=FALSE)
write.csv(edges,file.path(root,'inputs/neighbour_edges.csv'),row.names=FALSE)

moran <- function(x,w){z<-x-mean(x);length(x)/sum(w)*sum(z*(w%*%z))/sum(z^2)}
moran_rows <- function(x,w){z<-x-rowMeans(x);ncol(x)/sum(w)*rowSums((z%*%t(w))*z)/rowSums(z^2)}
res<-read.csv(file.path(primary_root,'results/conditional_residuals.csv'))
setup<-readRDS(file.path(primary_root,'inputs/setup.rds'))$base_setup;codes<-setup$codes;labels<-setup$labels
B<-9999L;seed<-2026092041L
set.seed(seed);perm_global<-replicate(B,sample.int(n))
set.seed(seed+1L);perm_cover<-replicate(B,{p<-seq_len(n);for(g in c('high','low')){ind<-which(plots$landscape==g);p[ind]<-sample(ind)};p})
perms<-list(unrestricted=perm_global,within_cover=perm_cover)
saveRDS(perms,file.path(root,'inputs/permutation_indices.rds'))
rows<-crosschecks<-list()
for(model in 'landscape_target')for(j in seq_along(codes)){
  d<-res[res$model==model&res$attribute==codes[j],];d<-d[match(plots$plot_id,d$plot_id),]
  stopifnot(nrow(d)==50,!anyNA(d$plot_id),identical(d$plot_id,plots$plot_id))
  x<-d$standardized_residual;stopifnot(all(is.finite(x)))
  for(ks in names(weights)){
    w<-weights[[ks]];obs<-moran(x,w)
    ape_value<-ape::Moran.I(x,w,scaled=FALSE)$observed
    stopifnot(abs(obs-ape_value)<1e-10)
    crosschecks[[length(crosschecks)+1]]<-data.frame(model=model,attribute=codes[j],k=as.integer(ks),explicit_I=obs,ape_I=ape_value)
    for(scheme in names(perms)){
      xx<-t(matrix(x[perms[[scheme]]],nrow=n));null<-moran_rows(xx,w)
      p_hi<-(1+sum(null>=obs))/(B+1);p_lo<-(1+sum(null<=obs))/(B+1)
      qq<-quantile(null,c(.025,.975))
      rows[[length(rows)+1]]<-data.frame(model=model,attribute=codes[j],label=labels[j],k=as.integer(ks),
        permutation=scheme,n_plots=n,nsim=B,Morans_I=obs,
        permutation_null_mean=mean(null),null_lower95=qq[1],null_upper95=qq[2],
        p_two_sided=min(1,2*min(p_hi,p_lo)),p_upper=p_hi,p_lower=p_lo)
    }
  }
}
tests<-do.call(rbind,rows);rownames(tests)<-NULL
fam<-interaction(tests$model,tests$k,tests$permutation,drop=TRUE)
tests$q_BH_16<-ave(tests$p_two_sided,fam,FUN=function(x)p.adjust(x,'BH'))
write.csv(tests,file.path(root,'results/Moran_all_permutation_tests.csv'),row.names=FALSE)
primary<-tests[tests$model=='landscape_target'&tests$k==4&tests$permutation=='unrestricted',]
write.csv(primary,file.path(root,'results/Moran_primary_k4.csv'),row.names=FALSE)
supplement_table<-primary[,c('attribute','label','Morans_I','p_two_sided','q_BH_16')]
names(supplement_table)<-c('Code','Attribute','Morans_I','Permutation_P_two_sided','BH_adjusted_Q')
write.csv(supplement_table,file.path(root,'results/Moran_summary_for_supplement.csv'),row.names=FALSE)
write.csv(do.call(rbind,crosschecks),file.path(root,'results/independent_ape_crosscheck.csv'),row.names=FALSE)


fit<-readRDS(fit_path);draws<-as.matrix(fit$fit)
select<-unique(round(seq(1,nrow(draws),length.out=4000)));draws<-draws[select,,drop=FALSE];nd<-nrow(draws)
pprows<-list();ppdraws<-list()
for(j in seq_along(codes)){
  d<-res[res$model=='landscape_target'&res$attribute==codes[j],];d<-d[match(plots$plot_id,d$plot_id),]
  mu<-sig<-matrix(NA_real_,nd,n)
  for(i in seq_len(n)){
    g<-match(plots$landscape[i],c('high','low'));c0<-setup$data$c[g,j]
    U<-draws[,sprintf('U[%d,%d]',g,j)];a<-U-c0
    b<-draws[,sprintf('b[%d,%d]',g,j)]*exp(draws[,sprintf('county_u[%d]',plots$county[i])])
    mu[,i]<-c0+a*(-expm1(-b*plots$age[i]));sig[,i]<-draws[,sprintf('sigma_y[%d,%d]',g,j)]
  }
  observed<-(matrix(rep(d$observed,each=nd),nrow=nd)-mu)/sig
  set.seed(2026092060L+j);replicated<-matrix(rnorm(nd*n),nrow=nd)
  for(ks in names(weights)){
    io<-moran_rows(observed,weights[[ks]]);ir<-moran_rows(replicated,weights[[ks]])
    po<-mean(ir>=io);qo<-quantile(io,c(.025,.5,.975));qr<-quantile(ir,c(.025,.5,.975))
    pprows[[length(pprows)+1]]<-data.frame(attribute=codes[j],label=labels[j],k=as.integer(ks),posterior_draws=nd,
      observed_discrepancy_lower=qo[1],observed_discrepancy_median=qo[2],observed_discrepancy_upper=qo[3],
      replicated_discrepancy_lower=qr[1],replicated_discrepancy_median=qr[2],replicated_discrepancy_upper=qr[3],
      posterior_predictive_upper_tail=po,posterior_predictive_two_tail=min(1,2*min(po,1-po)))
    ppdraws[[paste(codes[j],ks,sep='_')]]<-data.frame(posterior_draw_index=select,I_observed=io,I_replicated=ir)
  }
}
pp<-do.call(rbind,pprows);rownames(pp)<-NULL
write.csv(pp,file.path(root,'results/Moran_posterior_predictive_checks.csv'),row.names=FALSE)
saveRDS(ppdraws,file.path(root,'results/Moran_posterior_discrepancy_draws.rds'))

theme_set(theme_classic(base_size=10,base_family='Helvetica'))
plot_data<-tests[tests$model=='landscape_target'&tests$permutation=='unrestricted',]
plot_data$label<-factor(plot_data$label,levels=rev(labels));plot_data$k<-factor(plot_data$k,levels=c(3,4,5,6),labels=paste0('k = ',c(3,4,5,6)))
plot_data$flag<-ifelse(plot_data$q_BH_16<.05,'q < 0.05','q >= 0.05')
p<-ggplot(plot_data,aes(Morans_I,label))+
  geom_vline(xintercept=-1/(n-1),linetype=2,colour='#888888',linewidth=.3)+
  geom_errorbar(aes(xmin=null_lower95,xmax=null_upper95),orientation='y',width=.18,colour='#CCCCCC',linewidth=.8)+
  geom_point(aes(shape=flag),size=1.9,colour='black')+scale_shape_manual(values=c('q < 0.05'=17,'q >= 0.05'=16))+
  facet_wrap(~k,nrow=1)+labs(x="Residual Moran's I",y=NULL,shape=NULL,
    caption="Grey bars: central 95% permutation null intervals, not confidence intervals for Moran's I.\nDashed line: unrestricted randomization expectation. BH q values adjusted across 16 attributes within each k.")+
  theme(strip.background=element_blank(),strip.text=element_text(face='bold'),legend.position='top',axis.text=element_text(colour='black'),plot.caption=element_text(hjust=0,size=8))
savefig<-function(p,name,width,height){ggsave(file.path(root,'figures',paste0(name,'.png')),p,width=width,height=height,dpi=450,bg='white');
  ggsave(file.path(root,'figures',paste0(name,'.pdf')),p,width=width,height=height,device=grDevices::pdf,useDingbats=FALSE)}
savefig(p,'Supplementary_Fig_20',11,7.4)
ge<-edges[edges$k==4,];ia<-match(ge$from,plots$plot_id);ib<-match(ge$to,plots$plot_id)
ge$x<-plots$longitude[ia];ge$y<-plots$latitude[ia];ge$xend<-plots$longitude[ib];ge$yend<-plots$latitude[ib]
p<-ggplot()+geom_segment(data=ge,aes(x=x,y=y,xend=xend,yend=yend),colour='#CCCCCC',linewidth=.35)+
  geom_point(data=plots,aes(longitude,latitude,shape=landscape),size=2)+scale_shape_manual(values=c(high=16,low=1),labels=c(high='High cover',low='Low cover'))+
  coord_fixed(ratio=1/cos(mean(plots$latitude)*rad))+labs(x='Longitude (degrees E)',y='Latitude (degrees N)',shape=NULL,
    caption='Symmetrized 4-nearest-neighbour graph; distance calculated on the sphere.')+theme(legend.position='top',plot.caption=element_text(size=8))
savefig(p,'Primary_spatial_neighbour_graph',6.5,6.5)

overview<-do.call(rbind,lapply(split(tests,fam),function(z)data.frame(model=z$model[1],k=z$k[1],permutation=z$permutation[1],
  I_min=min(z$Morans_I),I_max=max(z$Morans_I),p_min=min(z$p_two_sided),q_min=min(z$q_BH_16),n_nominal_p_lt_05=sum(z$p_two_sided<.05),n_BH_q_lt_05=sum(z$q_BH_16<.05))))
write.csv(overview,file.path(root,'results/Moran_overview.csv'),row.names=FALSE)
stopifnot(identical(tools::md5sum(source_path),original_hash))
stopifnot(identical(tools::md5sum(source_files),source_hashes))
manifest<-list(status='computed',n_plots=n,n_attributes=length(codes),permutations=B,
  primary_k=4,sensitivity_k=c(3,5,6),primary=primary,overview=overview,posterior_predictive_k4=pp[pp$k==4,],
  graph_summary=graphs,source_hashes=as.list(source_hashes),source_unchanged=TRUE,
  seeds=list(unrestricted=seed,within_cover=seed+1L,ppc_base=2026092060L))
write_json(manifest,file.path(root,'results/result_manifest.json'),pretty=TRUE,auto_unbox=TRUE)
capture.output(sessionInfo(),file=file.path(root,'results/sessionInfo.txt'))
print(primary[,c('attribute','label','Morans_I','p_two_sided','q_BH_16')],row.names=FALSE)
print(overview[overview$model=='landscape_target',],row.names=FALSE);print(graphs,row.names=FALSE)
