
suppressPackageStartupMessages({library(readxl); library(fluxweb); library(vegan); library(igraph)})
args <- commandArgs(trailingOnly=TRUE)
if (length(args)>1) stop('Supply at most one metabolic-coefficient CSV or XLSX file.')
this <- sub('^--file=', '', commandArgs()[grepl('^--file=',commandArgs())])
this <- gsub('~+~',' ',this,fixed=TRUE)
root <- normalizePath(file.path(dirname(this),'..'))
dir.create(file.path(root,'results'),recursive=TRUE,showWarnings=FALSE)
source(file.path(root,'code/normal_overlap_helpers.R'))
raw <- read.csv(file.path(root,'inputs/plot_guild_inputs.csv'),check.names=FALSE)
sc <- read.csv(file.path(root,'inputs/resolution_scenario_guilds.csv'),check.names=FALSE)
map <- read.csv(file.path(root,'inputs/group_mapping_15_29_58.csv'))
coefficient_file <- if(length(args)) args[1] else file.path(root,'inputs/metabolic_coefficients.csv')
met <- if(tolower(tools::file_ext(coefficient_file))=='csv') {
  read.csv(coefficient_file,check.names=FALSE,stringsAsFactors=FALSE)
} else {
  as.data.frame(read_xlsx(coefficient_file,sheet='Raw_metabolicRates'))
}
met <- met[met$MetabolicType %in% unique(raw$MetabolicType[raw$role=='consumer']),]
stopifnot(!anyDuplicated(met$MetabolicType),
          all(unique(raw$MetabolicType[raw$role=='consumer']) %in% met$MetabolicType),
          all(c('PerMass_Exponent','E','ln_i0_watt') %in% names(met)))
if(length(args)) write.csv(met,file.path(root,'inputs/metabolic_coefficients.csv'),row.names=FALSE)
diet_cols <- c('P','L','S','B','F','Fa')
normalise <- function(a) {
  nz <- which(colSums(a)>0)
  if(length(nz)) a[,nz] <- sweep(a[,nz,drop=FALSE],2,colSums(a)[nz],'/')
  a
}
original_diets <- function(z) {
  a <- t(as.matrix(z[,diet_cols]))
  omn <- which(apply(z[,diet_cols[1:5],drop=FALSE],1,function(v) any(v==1)) & z$Fa==1)
  a[a==.5] <- .2
  a <- normalise(a)
  if(length(omn)) {
    a[6,omn] <- .5
    a[1:5,omn] <- .5*normalise(a[1:5,omn,drop=FALSE])
  }
  colnames(a) <- z$Group
  a
}
preferences <- function(z,diet,scenario) {
  n <- nrow(z); ci <- which(z$role=='consumer'); ri <- which(z$role=='resource')
  size <- matrix(1,n,n)
  for(i in ci) for(j in ci) {
    shift <- z$PPMRopt[j]*log10(100)
    if(scenario=='Fine58') {
      
      
      center <- z$MassMean[j]-shift
      mu2 <- center+(z$dist_mu[j]-z$MassMean[j])*z$PPMRwidth[j]
      lo2 <- center+(z$dist_lower[j]-z$MassMean[j])*z$PPMRwidth[j]
      hi2 <- center+(z$dist_upper[j]-z$MassMean[j])*z$PPMRwidth[j]
      v <- truncated_overlap(z$dist_mu[i],z$dist_sd[i],z$dist_lower[i],z$dist_upper[i],
                             mu2,z$dist_sd[j]*z$PPMRwidth[j],lo2,hi2)
    } else v <- normal_overlap(z$MassMean[i],z$MassSD[i],z$MassMean[j]-shift,z$MassSD[j]*z$PPMRwidth[j])
    size[i,j] <- round(v,3)
  }
  protect <- z$Carnivore*z$Agility*z$PhysicalProtection*z$Metabolites
  protect[ri] <- 1
  spatial <- matrix(1,n,n)
  spatial[ci,ci] <- 1-as.matrix(vegdist(z[ci,c('above','epi','hemi','eu')],method='bray'))
  a <- size*spatial*protect
  a[ci,] <- normalise(a[ci,,drop=FALSE])
  a[ci,] <- sweep(a[ci,,drop=FALSE],2,diet[6,],'*')
  a[ri,] <- diet[1:5,]
  a <- round(a,5)
  a[!is.finite(a)] <- 0
  dimnames(a) <- list(z$Group,z$Group)
  a
}

metrics <- function(z,a,flow,valid,seed) {
  ci <- which(z$role=='consumer'); ri <- which(z$role=='resource')
  binary <- a>0
  
  diag(binary) <- FALSE
  graph <- graph_from_adjacency_matrix(binary,mode='directed',diag=FALSE)
  components_strong <- components(graph,mode='strong')
  undirected <- as_undirected(graph,mode='collapse')
  set.seed(seed)
  mods <- if(ecount(undirected)>0) replicate(20,modularity(cluster_louvain(undirected))) else NA_real_
  nodf <- if(sum(binary)>0) unname(nestednodf(binary,order=TRUE,weighted=FALSE)$statistic['NODF']) else NA_real_
  result <- c(consumer_nodes=length(ci),directed_links=sum(binary),
              connectance=sum(binary)/(nrow(z)*(nrow(z)-1)),
              largest_SCC=max(components_strong$csize),
              undirected_modularity=if(all(is.na(mods))) NA_real_ else max(mods),NODF=nodf)
  ef <- c(total_energy_flux=NA_real_,canopy_energy_flux=NA_real_,ground_energy_flux=NA_real_,
          living_plant_flux=NA_real_,litter_flux=NA_real_,fungal_flux=NA_real_,bacterial_flux=NA_real_)
  if(valid) {
    ef[1] <- sum(flow)
    ef[2] <- sum(flow[,z$BroadCategory=='Canopy arthropods',drop=FALSE])
    ef[3] <- sum(flow[,z$BroadCategory=='Ground-active arthropods',drop=FALSE])
    for (pair in list(c('living_plant_flux','Resources: Living plant material'),
                     c('litter_flux','Resources: Leaf and root litter'),
                     c('fungal_flux','Resources: Fungi'),c('bacterial_flux','Resources: Bacteria'))) {
      ef[pair[1]] <- sum(flow[z$Group==pair[2],,drop=FALSE])
    }
  }
  c(result,ef)
}

out <- list(); diagnostics <- list(); saved_networks <- list(); counter <- 0
for(plot in unique(raw$plot)) {
  orig <- raw[raw$plot==plot & raw$role=='consumer',]
  coef <- met[match(orig$MetabolicType,met$MetabolicType),]
  rates <- exp(coef$ln_i0_watt+coef$PerMass_Exponent*log(10^orig$MassMean/1000)-coef$E/(.0000862*(273.15+5.7)))
  demands <- setNames(rates*orig$Biomass,orig$Group)
  exponents <- setNames(coef$PerMass_Exponent+1,orig$Group)
  base_diets <- original_diets(orig)
  for(scenario in c('Original29','Coarse15','Fine58')) {
    z <- sc[sc$plot==plot & sc$scenario==scenario,]
    z <- z[order(z$role!='resource',z$source_row,z$Group),]
    ci <- which(z$role=='consumer'); ri <- which(z$role=='resource')
    D <- numeric(nrow(z)); diet <- matrix(0,6,nrow(z))
    for(j in ci) {
      if(scenario=='Coarse15') {
        parents <- map$original_group[map$coarse_group==z$Group[j]]
        parents <- parents[parents %in% names(demands)]
        D[j] <- sum(demands[parents])
        diet[,j] <- drop(base_diets[,parents,drop=FALSE] %*% (demands[parents]/D[j]))
      } else {
        parent <- z$parent_group[j]
        D[j] <- demands[parent]
        if(scenario=='Fine58') {
          sd <- orig$MassSD[match(parent,orig$Group)]
          fraction <- pnorm(-exponents[parent]*log(10)*sd)
          D[j] <- D[j]*if(grepl('__small$',z$Group[j])) fraction else 1-fraction
        }
        diet[,j] <- base_diets[,parent]
      }
    }
    stopifnot(abs(sum(D)/sum(demands)-1)<1e-12)
    a <- preferences(z,diet,scenario)
    ea <- round(plogis(.471*z$PropN*100-2.097),2)
    zero_intake <- z$Group[ci[colSums(a)[ci]==0]]
    flow_error <- ''
    flow <- tryCatch(fluxing(mat=a,biomasses=z$Biomass,losses=D,efficiencies=ea,
                            bioms.prefs=FALSE,bioms.losses=FALSE,ef.level='prey'),
                     error=function(e) {flow_error <<- conditionMessage(e); matrix(NA_real_,nrow(z),nrow(z))})
    recovered <- colSums(flow*ea)-rowSums(flow)
    balance_error <- max(abs(recovered[ci]-D[ci]))/max(sum(D),.Machine$double.eps)
    valid <- !nzchar(flow_error) && !length(zero_intake) && all(is.finite(flow)) &&
             min(flow)>=-1e-10 && balance_error<1e-7
    m <- metrics(z,a,flow,valid,20260921+counter)
    out[[length(out)+1]] <- data.frame(plot=plot,scenario=scenario,metric=names(m),value=as.numeric(m))
    diagnostics[[length(diagnostics)+1]] <- data.frame(plot=plot,scenario=scenario,
      consumer_nodes=length(ci),total_biomass=sum(z$Biomass[ci]),total_metabolic_demand=sum(D),
      positive_demand_nodes_without_intake=length(zero_intake),missing_intake_groups=paste(zero_intake,collapse=';'),
      energy_balance_relative_error=balance_error,energy_valid=valid,flux_error=flow_error)
    saved_networks[[paste(plot,scenario,sep='__')]] <- list(nodes=z,preferences=a,flow=flow,energy_valid=valid,metabolic_demand=D)
    counter <- counter+1
  }
  cat(plot,'done\n')
}
write.csv(do.call(rbind,out),file.path(root,'results/plot_metrics.csv'),row.names=FALSE)
dia <- do.call(rbind,diagnostics)
write.csv(dia,file.path(root,'results/network_diagnostics.csv'),row.names=FALSE)
saveRDS(saved_networks,file.path(root,'results/resolution_networks.rds'))
print(aggregate(energy_valid~scenario,dia,sum))
cat('Finished',counter,'networks. Invalid energetic scenarios are NA, never set to zero.\n')
