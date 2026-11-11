
plot_resolution_sensitivity <- function(root) {
  suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
  resdir <- file.path(root,"results"); figdir <- file.path(root,"figures")
  paired <- read.csv(file.path(resdir,"figure_resolution_paired_comparisons.csv"))
  models <- read.csv(file.path(resdir,"figure_resolution_cover_mixed_models.csv"))
  validity <- read.csv(file.path(resdir,"resolution_energy_validity_summary.csv"))
  scenarios <- c("Original29","Coarse15","Fine58")
  metric_labels <- c(consumer_nodes="Consumer nodes",directed_links="Directed links",
    connectance="Directed connectance",largest_SCC="Largest strongly connected component",
    undirected_modularity="Undirected modularity",NODF="Nestedness (NODF)",
    total_energy_flux="Total energy flux",canopy_energy_flux="Canopy energy flux",
    ground_energy_flux="Ground-active energy flux",living_plant_flux="Living-plant pathway",
    litter_flux="Litter pathway",fungal_flux="Fungal pathway",bacterial_flux="Bacterial pathway")
  energy_metrics <- names(metric_labels)[7:13]
  paired$metric_label <- factor(metric_labels[paired$metric],levels=rev(unname(metric_labels)))
  models$metric_label <- factor(metric_labels[models$metric],levels=rev(unname(metric_labels)))
  paired$scenario <- factor(paired$scenario,levels=scenarios)
  models$scenario <- factor(models$scenario,levels=scenarios)
  cols <- c(Original29="#777777",Coarse15="#333333",Fine58="#000000")
  shapes <- c(Original29=16,Coarse15=15,Fine58=17)
  legends <- c(Original29="Original (29)",Coarse15="Coarse (15)",Fine58="Fine (58)")
  base_theme <- theme_classic(base_size=12.5,base_family="sans")+
    theme(axis.text=element_text(colour="black",size=11.5),axis.title=element_text(size=12),
      plot.title=element_text(size=13.2,face="bold",margin=margin(b=10)),
      axis.ticks.y=element_blank(),axis.line.y=element_blank(),
      panel.grid.major.y=element_line(colour="#eeeeee",linewidth=.25),
      plot.margin=margin(6,8,6,8),legend.title=element_blank())
  pd <- position_dodge(width=.55)
  p_rho <- ggplot(paired,aes(spearman_rho,metric_label,colour=scenario,shape=scenario))+
    geom_vline(xintercept=c(0,1),colour="#d0d0d0",linewidth=.3,linetype="dotted")+
    geom_point(position=pd,size=2.1,na.rm=TRUE)+
    scale_colour_manual(values=cols,breaks=scenarios,labels=legends,drop=FALSE)+
    scale_shape_manual(values=shapes,breaks=scenarios,labels=legends,drop=FALSE)+
    guides(colour="none",shape="none")+
    scale_x_continuous(limits=c(-1,1.04),breaks=c(-1,-.5,0,.5,1))+
    labs(title="Agreement with the 29-group\nreconstruction",x="Spearman rank correlation",y=NULL)+base_theme
  p_cover <- ggplot(models,aes(estimate,metric_label,colour=scenario,shape=scenario))+
    geom_vline(xintercept=0,colour="#bdbdbd",linewidth=.35,linetype="dashed")+
    geom_errorbar(aes(xmin=lower95,xmax=upper95),orientation="y",width=.14,
      position=pd,linewidth=.38,na.rm=TRUE)+geom_point(position=pd,size=1.9,na.rm=TRUE)+
    scale_colour_manual(values=cols,breaks=scenarios,labels=legends,drop=FALSE)+
    scale_shape_manual(values=shapes,breaks=scenarios,labels=legends,drop=FALSE)+
    labs(title="Landscape effect in restored\ngrasslands",
      x="High minus low cover\n(standardized effect, 95% CI)",y=NULL)+
    base_theme+theme(axis.text.y=element_blank())
  figure <- (p_rho+p_cover+plot_layout(widths=c(1,1.25),guides="collect")+
    plot_annotation(title="Exploratory food-web resolution sensitivity",
      theme=theme(plot.title=element_text(size=16,face="bold")))) &
    theme(legend.position="bottom",legend.text=element_text(size=11.2))
  ggsave(file.path(figdir,"Food_web_resolution_sensitivity.pdf"),figure,
    width=11.7,height=8.2,device="pdf",useDingbats=FALSE)
  ggsave(file.path(figdir,"Food_web_resolution_sensitivity.png"),figure,
    width=11.7,height=8.2,dpi=600,bg="white")
  rho_counts <- paired[paired$metric=="total_energy_flux",c("scenario","n_common")]
  model_counts <- unique(models$n[models$metric %in% energy_metrics])
  structure_model_counts <- unique(models$n[!models$metric %in% energy_metrics])
  sampling_note <- paste0("Structural ranks: 70 plots. Energy ranks: coarse n = ",
    rho_counts$n_common[rho_counts$scenario=="Coarse15"],", fine n = ",
    rho_counts$n_common[rho_counts$scenario=="Fine58"]," jointly valid plots.\n",
    "Restored-plot models: structural n = ",paste(structure_model_counts,collapse=","),
    "; energy n = ",paste(model_counts,collapse=",")," (common to all three resolutions).")
  invisible(list(sampling_note=sampling_note,
    fine_invalid=validity$energy_invalid[validity$scenario=="Fine58"],
    fine_total=validity$n_networks[validity$scenario=="Fine58"]))
}
if(sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  stopifnot(length(args)==1L)
  plot_resolution_sensitivity(normalizePath(args[1],mustWork=TRUE))
}
