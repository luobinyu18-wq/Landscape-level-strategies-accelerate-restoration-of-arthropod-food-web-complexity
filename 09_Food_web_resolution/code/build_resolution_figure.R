



suppressPackageStartupMessages(library(lme4))

build_resolution_figure <- function(root, output_root=root) {
  root <- normalizePath(root, mustWork=TRUE)
  dir.create(output_root, recursive=TRUE, showWarnings=FALSE)
  output_root <- normalizePath(output_root, mustWork=TRUE)
  resdir <- file.path(root,'results')
  outdir <- file.path(output_root,'results')
  dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
  input_paths <- c(file.path(resdir,'plot_metrics.csv'),
    file.path(resdir,'network_diagnostics.csv'),
    file.path(resdir,'resolution_paired_comparisons.csv'),
    file.path(resdir,'resolution_cover_mixed_models.csv'),
    file.path(root,'..','01_Primary_recovery','inputs','plot_metadata.csv'))
  input_hashes <- tools::md5sum(input_paths)
  dat <- read.csv(input_paths[1], check.names=FALSE)
  dia <- read.csv(input_paths[2], check.names=FALSE)
  paired <- read.csv(input_paths[3], check.names=FALSE)
  models <- read.csv(input_paths[4], check.names=FALSE,
    colClasses=c(warnings='character',messages='character',error='character'))
  meta <- read.csv(input_paths[5], check.names=FALSE)
  original_paired <- paired
  original_models <- models
  scenarios <- c('Original29','Coarse15','Fine58')
  energy <- c('total_energy_flux','canopy_energy_flux','ground_energy_flux',
    'living_plant_flux','litter_flux','fungal_flux','bacterial_flux')
  excluded_plot <- 'AG-7'
  key <- function(a,b) paste(a,b,sep='::')
  stopifnot(!anyDuplicated(dat[c('plot','scenario','metric')]),
    !anyDuplicated(dia[c('plot','scenario')]), !anyDuplicated(meta$plot_id))
  valid <- dia$energy_valid[match(key(dat$plot,dat$scenario),key(dia$plot,dia$scenario))]
  stopifnot(!anyNA(valid))
  dat$value[dat$metric %in% energy & !valid] <- NA_real_
  plot_sets <- list()
  for(m in energy) {
    for(s in scenarios[-1]) {
      a <- dat[dat$metric==m & dat$scenario=='Original29' & dat$plot!=excluded_plot,c('plot','value')]
      b <- dat[dat$metric==m & dat$scenario==s & dat$plot!=excluded_plot,c('plot','value')]
      z <- merge(a,b,by='plot',suffixes=c('_original','_alternative'),all=TRUE)
      common <- is.finite(z$value_original) & is.finite(z$value_alternative)
      q <- z[common,]
      relative_ok <- common & z$value_original!=0
      pct <- 100*(z$value_alternative[relative_ok]-z$value_original[relative_ok])/z$value_original[relative_ok]
      i <- which(paired$metric==m & paired$scenario==s)
      stopifnot(length(i)==1, nrow(q)==if(s=='Coarse15') 67 else 41)
      paired$n_common[i] <- nrow(q)
      paired$spearman_rho[i] <- cor(q$value_original,q$value_alternative,method='spearman')
      paired$n_relative[i] <- length(pct)
      paired$median_relative_change_pct[i] <- median(pct)
      paired$q25_relative_change_pct[i] <- unname(quantile(pct,.25))
      paired$q75_relative_change_pct[i] <- unname(quantile(pct,.75))
      paired$status[i] <- 'ok'
      plot_sets[[length(plot_sets)+1L]] <- data.frame(panel='rank_correlation',metric=m,scenario=s,plot=q$plot)
    }
    sets <- lapply(scenarios,function(s) {
      z <- dat[dat$metric==m & dat$scenario==s & grepl('^AG-',dat$plot),]
      z$plot[is.finite(z$value) & z$plot!=excluded_plot]
    })
    common <- Reduce(intersect,sets)
    stopifnot(length(common)==32, !excluded_plot %in% common)
    for(s in scenarios) {
      z <- dat[dat$metric==m & dat$scenario==s & dat$plot %in% common,c('plot','value')]
      z <- merge(z,meta,by.x='plot',by.y='plot_id',all.x=TRUE)
      stopifnot(!anyNA(z[c('age','landscape','county')]))
      z$landscape <- factor(z$landscape,levels=c('low','high'))
      z$county <- factor(z$county)
      stopifnot(sum(z$landscape=='high')==14,sum(z$landscape=='low')==18)
      i <- which(models$metric==m & models$scenario==s)
      stopifnot(length(i)==1)
      warning_text <- message_text <- character()
      mu <- mean(z$value); sigma <- sd(z$value)
      z$value_z <- (z$value-mu)/sigma
      fit <- withCallingHandlers(
        lmer(value_z~log1p(age)+landscape+(1|county),data=z,REML=FALSE),
        warning=function(w){warning_text <<- c(warning_text,conditionMessage(w));invokeRestart('muffleWarning')},
        message=function(msg){message_text <<- c(message_text,conditionMessage(msg));invokeRestart('muffleMessage')})
      co <- coef(summary(fit))
      models$n[i] <- nrow(z)
      models$n_low[i] <- sum(z$landscape=='low')
      models$n_high[i] <- sum(z$landscape=='high')
      models$n_counties[i] <- nlevels(z$county)
      models$response_mean[i] <- mu
      models$response_sd[i] <- sigma
      models$estimate[i] <- co['landscapehigh','Estimate']
      models$std_error[i] <- co['landscapehigh','Std. Error']
      models$lower95[i] <- models$estimate[i]-qnorm(.975)*models$std_error[i]
      models$upper95[i] <- models$estimate[i]+qnorm(.975)*models$std_error[i]
      models$age_estimate[i] <- co['log1p(age)','Estimate']
      models$age_std_error[i] <- co['log1p(age)','Std. Error']
      models$county_sd[i] <- attr(VarCorr(fit)$county,'stddev')[1]
      models$singular[i] <- isSingular(fit,tol=1e-4)
      cv <- fit@optinfo$conv
      cv_messages <- cv$lme4$messages
      cv_only <- cv_messages[!grepl('boundary.*singular',cv_messages,ignore.case=TRUE)]
      models$converged[i] <- isTRUE(all(cv$opt==0)) && !length(cv_only)
      models$status[i] <- if(!models$converged[i]) 'convergence_warning' else if(models$singular[i]) 'singular_fit' else 'ok'
      if(length(cv_messages)) message_text <- c(message_text,cv_messages)
      models$warnings[i] <- paste(unique(warning_text),collapse=' | ')
      models$messages[i] <- paste(unique(message_text),collapse=' | ')
      models$error[i] <- ''
      plot_sets[[length(plot_sets)+1L]] <- data.frame(panel='landscape_effect',metric=m,scenario=s,plot=z$plot)
    }
  }
  structural_paired <- !paired$metric %in% energy
  structural_models <- !models$metric %in% energy
  stopifnot(identical(paired[structural_paired,],original_paired[structural_paired,]),
    identical(models[structural_models,],original_models[structural_models,]),
    all(models$converged),identical(input_hashes,tools::md5sum(input_paths)))
  write.csv(paired,file.path(outdir,'figure_resolution_paired_comparisons.csv'),row.names=FALSE)
  write.csv(models,file.path(outdir,'figure_resolution_cover_mixed_models.csv'),row.names=FALSE)
  exclusions <- data.frame(plot=excluded_plot,metric=energy,
    analysis='Figure energy rank correlations and landscape-effect comparisons',
    reason='Fine-resolution reconstruction produced self-loop-dominated flux amplification')
  write.csv(exclusions,file.path(outdir,'figure_resolution_exclusions.csv'),row.names=FALSE)
  write.csv(do.call(rbind,plot_sets),file.path(outdir,'figure_resolution_plot_sets.csv'),row.names=FALSE)
  checks <- data.frame(check=c('structural_correlations_unchanged','structural_models_unchanged',
    'source_inputs_unchanged','all_models_converged','energy_model_sample_size',
    'energy_high_cover_count','energy_low_cover_count'),
    value=c('TRUE','TRUE','TRUE','TRUE','32','14','18'))
  write.csv(checks,file.path(outdir,'figure_resolution_checks.csv'),row.names=FALSE)
  invisible(list(paired=paired,models=models,checks=checks))
}
if(sys.nframe()==0L) {
  args <- commandArgs(trailingOnly=TRUE)
  if(length(args)<1L || length(args)>2L) stop('Supply the analysis folder and optionally an output folder.')
  build_resolution_figure(args[1],if(length(args)==2L) args[2] else args[1])
}
