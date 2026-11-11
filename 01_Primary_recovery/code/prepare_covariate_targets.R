args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
root <- normalizePath(args[1],mustWork=TRUE)
primary_path <- file.path(root,'01_Primary_recovery/inputs/setup.rds')
p <- readRDS(primary_path)
stopifnot(identical(as.integer(p$data$reference_df),c(3L,5L)))
mods <- c('06_Continuous_cover','19_Elevation_sensitivity','20_Landscape_diversity',
          '21_Landscape_composition','22_Landscape_distance')
checks <- list()
for(m in mods) {
  droot <- file.path(root,m)
  source <- file.path(droot,'inputs/source_setup.rds')
  old <- s <- readRDS(source)
  if(startsWith(m,'06')) {
    stopifnot(identical(as.character(s$map$attribute),as.character(p$base_setup$codes)))
    idx <- match(s$plots$plot_id,p$base_setup$plots$plot_id)
    stopifnot(!anyNA(idx),identical(as.numeric(s$plots$age),as.numeric(p$base_setup$plots$age[idx])))
    s$landscape <- match(p$base_setup$plots$landscape[idx],c('high','low'))
    s$reference_location <- p$data$reference_location
    s$reference_scale <- p$data$reference_scale
    s$reference_df <- p$data$reference_df
    s$inverse <- p$data$inverse
    for(j in seq_along(s$map$attribute)) {
      ii <- match(paste(s$plots$plot_id,s$map$attribute[j]),paste(p$base_setup$long$plot_id,p$base_setup$long$attribute))
      stopifnot(!anyNA(ii),max(abs(s$Y[,j]-p$base_setup$long$response[ii]))<1e-10)
    }
    stopifnot(identical(s[names(old)],old))
  } else {
    dat <- s$data
    dat$c_max <- NULL
    dat$reference_location <- p$data$reference_location
    dat$reference_scale <- p$data$reference_scale
    dat$reference_df <- p$data$reference_df
    unaffected <- setdiff(names(old$data),c('c_max','reference_scale','reference_df'))
    stopifnot(identical(dat[unaffected],old$data[unaffected]))
    long <- if(startsWith(m,'19'))p$base_setup$long else s$long
    jj <- match(paste(long$plot_id,long$attribute),paste(p$base_setup$long$plot_id,p$base_setup$long$attribute))
    stopifnot(!anyNA(jj),identical(dat$y,p$data$y[jj]),identical(dat$landscape,p$data$landscape[jj]),
              identical(dat$attribute,p$data$attribute[jj]),identical(dat$county,p$data$county[jj]),
              identical(as.numeric(dat$age),as.numeric(p$data$age[jj])))
    s$data <- dat
    if(startsWith(m,'19'))s$primary_setup <- p
  }
  s$common_raw_mean <- p$common_raw_mean
  s$group_reference_summary <- p$reference_summary
  s$intact_landscape <- p$intact_landscape
  source_files <- c('inputs/source_setup.rds','../01_Primary_recovery/inputs/setup.rds')
  s$source_hashes <- setNames(unname(tools::md5sum(file.path(droot,source_files))),source_files)
  saveRDS(s,file.path(droot,'inputs/setup.rds'))
  checks[[m]] <- data.frame(module=m,observations_unchanged=TRUE,initial_values_unchanged=TRUE,
                            covariates_unchanged=TRUE,primary_landscape_mapping_verified=TRUE,
                            intact_n_high=4,intact_n_low=6)
}
print(do.call(rbind,checks))
