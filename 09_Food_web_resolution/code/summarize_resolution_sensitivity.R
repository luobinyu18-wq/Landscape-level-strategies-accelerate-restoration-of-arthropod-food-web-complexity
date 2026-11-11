

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(lme4)
})
args <- commandArgs(trailingOnly = FALSE)
this <- sub("^--file=", "", args[grepl("^--file=", args)])
this <- gsub("~+~", " ", this, fixed = TRUE)
root <- normalizePath(file.path(dirname(this), ".."))
resdir <- file.path(root, "results")
figdir <- file.path(root, "figures")
dir.create(figdir, recursive = TRUE, showWarnings = FALSE)
required <- file.path(resdir, c("plot_metrics.csv", "network_diagnostics.csv"))
if (!all(file.exists(required))) stop("Run run_resolution_sensitivity.R to completion first.")
dat <- read.csv(required[1], check.names = FALSE)
dia <- read.csv(required[2], check.names = FALSE)
meta_path <- file.path(root, "..", "01_Primary_recovery", "inputs", "plot_metadata.csv")
meta <- read.csv(meta_path, check.names = FALSE)
scenarios <- c("Original29", "Coarse15", "Fine58")
metric_labels <- c(
  consumer_nodes = "Consumer nodes",
  directed_links = "Directed links",
  connectance = "Directed connectance",
  largest_SCC = "Largest strongly connected component",
  undirected_modularity = "Undirected modularity",
  NODF = "Nestedness (NODF)",
  total_energy_flux = "Total energy flux",
  canopy_energy_flux = "Canopy energy flux",
  ground_energy_flux = "Ground-active energy flux",
  living_plant_flux = "Living-plant pathway",
  litter_flux = "Litter pathway",
  fungal_flux = "Fungal pathway",
  bacterial_flux = "Bacterial pathway"
)
metric_order <- names(metric_labels)
energy_metrics <- metric_order[7:13]
stopifnot(setequal(unique(dat$metric), metric_order),
          setequal(unique(dat$scenario), scenarios),
          !anyDuplicated(dat[c("plot", "scenario", "metric")]),
          !anyDuplicated(dia[c("plot", "scenario")]),
          length(unique(dat$plot)) == 70,
          nrow(dat) == 70 * 3 * 13,
          nrow(dia) == 70 * 3,
          !anyDuplicated(meta$plot_id),
          nrow(meta) == 50,
          setequal(unique(dat$plot[grepl("^AG-", dat$plot)]), meta$plot_id))
if (!is.logical(dia$energy_valid)) dia$energy_valid <- as.logical(dia$energy_valid)
key <- function(a, b) paste(a, b, sep = "::")
dat$energy_valid <- dia$energy_valid[match(key(dat$plot, dat$scenario), key(dia$plot, dia$scenario))]
stopifnot(!anyNA(dat$energy_valid))
invalid_energy <- dat$metric %in% energy_metrics & !dat$energy_valid
dat$value[invalid_energy] <- NA_real_
dat$state <- sub("-.*$", "", dat$plot)
stopifnot(all(dat$state %in% c("NG", "ED", "AG")))



paired <- list()
for (m in metric_order) for (s in scenarios[-1]) {
  a <- dat[dat$metric == m & dat$scenario == "Original29", c("plot", "value")]
  b <- dat[dat$metric == m & dat$scenario == s, c("plot", "value")]
  z <- merge(a, b, by = "plot", suffixes = c("_original", "_alternative"), all = TRUE)
  valid <- is.finite(z$value_original) & is.finite(z$value_alternative)
  q <- z[valid, ]
  relative_ok <- valid & z$value_original != 0
  rho <- if (nrow(q) >= 3 && sd(q$value_original) > 0 && sd(q$value_alternative) > 0) {
    cor(q$value_original, q$value_alternative, method = "spearman")
  } else NA_real_
  pct <- 100 * (z$value_alternative[relative_ok] - z$value_original[relative_ok]) / z$value_original[relative_ok]
  paired[[length(paired) + 1L]] <- data.frame(
    metric = m, scenario = s, n_common = nrow(q), spearman_rho = rho,
    n_relative = length(pct), median_relative_change_pct = if(length(pct)) median(pct) else NA_real_,
    q25_relative_change_pct = if(length(pct)) unname(quantile(pct,.25)) else NA_real_,
    q75_relative_change_pct = if(length(pct)) unname(quantile(pct,.75)) else NA_real_,
    status = if(is.finite(rho)) "ok" else "rank_correlation_undefined"
  )
}
paired <- do.call(rbind, paired)
write.csv(paired, file.path(resdir, "resolution_paired_comparisons.csv"), row.names = FALSE)

state_summary <- list(); contrasts <- list()
for (m in metric_order) for (s in scenarios) {
  zz <- dat[dat$metric == m & dat$scenario == s, ]
  for (st in c("NG", "ED", "AG")) {
    v <- zz$value[zz$state == st & is.finite(zz$value)]
    state_summary[[length(state_summary) + 1L]] <- data.frame(
      metric=m, scenario=s, state=st, n=length(v),
      mean=if(length(v)) mean(v) else NA_real_, sd=if(length(v)>1) sd(v) else NA_real_
    )
  }
  ng <- zz$value[zz$state == "NG" & is.finite(zz$value)]
  ed <- zz$value[zz$state == "ED" & is.finite(zz$value)]
  delta <- if(length(ng) && length(ed)) mean(ng)-mean(ed) else NA_real_
  contrasts[[length(contrasts)+1L]] <- data.frame(
    metric=m, scenario=s, n_NG=length(ng), n_ED=length(ed),
    mean_NG=if(length(ng)) mean(ng) else NA_real_,
    mean_ED=if(length(ed)) mean(ed) else NA_real_,
    NG_minus_ED=delta,
    direction=if(!is.finite(delta)) "unavailable" else if(delta>0) "NG > ED" else if(delta<0) "NG < ED" else "NG = ED"
  )
}
state_summary <- do.call(rbind,state_summary)
contrasts <- do.call(rbind,contrasts)

original_directions <- setNames(contrasts$direction[contrasts$scenario=="Original29"],
                                contrasts$metric[contrasts$scenario=="Original29"])
contrasts$same_direction_as_original <- contrasts$direction == original_directions[contrasts$metric]
contrasts$same_direction_as_original[contrasts$direction=="unavailable"] <- NA
write.csv(state_summary,file.path(resdir,"resolution_state_summary.csv"),row.names=FALSE)
write.csv(contrasts,file.path(resdir,"resolution_NG_ED_direction_available.csv"),row.names=FALSE)


common_contrasts <- list()
for(m in metric_order) {
  sets <- lapply(scenarios,function(s) {
    z <- dat[dat$metric==m & dat$scenario==s,]
    z$plot[is.finite(z$value)]
  })
  common <- Reduce(intersect,sets)
  for(s in scenarios) {
    z <- dat[dat$metric==m & dat$scenario==s & dat$plot %in% common,]
    ng <- z$value[z$state=="NG"]
    ed <- z$value[z$state=="ED"]
    delta <- if(length(ng) && length(ed)) mean(ng)-mean(ed) else NA_real_
    common_contrasts[[length(common_contrasts)+1L]] <- data.frame(
      metric=m,scenario=s,n_common_all_states=length(common),n_NG=length(ng),n_ED=length(ed),
      mean_NG=if(length(ng)) mean(ng) else NA_real_,sd_NG=if(length(ng)>1) sd(ng) else NA_real_,
      mean_ED=if(length(ed)) mean(ed) else NA_real_,sd_ED=if(length(ed)>1) sd(ed) else NA_real_,
      NG_minus_ED=delta,
      direction=if(!is.finite(delta)) "unavailable" else if(delta>0) "NG > ED" else if(delta<0) "NG < ED" else "NG = ED")
  }
}
contrasts <- do.call(rbind,common_contrasts)
original_directions <- setNames(contrasts$direction[contrasts$scenario=="Original29"],
                                contrasts$metric[contrasts$scenario=="Original29"])
contrasts$same_direction_as_original <- contrasts$direction == original_directions[contrasts$metric]
contrasts$same_direction_as_original[contrasts$direction=="unavailable"] <- NA
write.csv(contrasts,file.path(resdir,"resolution_NG_ED_direction.csv"),row.names=FALSE)



models <- list(); exclusions <- list()
for (m in metric_order) {
  sets <- lapply(scenarios,function(s) {
    z <- dat[dat$metric==m & dat$scenario==s & dat$state=="AG",]
    z$plot[is.finite(z$value)]
  })
  common <- Reduce(intersect,sets)
  removed <- setdiff(meta$plot_id,common)
  if(length(removed)) exclusions[[length(exclusions)+1L]] <- data.frame(metric=m,plot=removed,reason="not_finite_in_all_three_scenarios")
  for(s in scenarios) {
    z <- dat[dat$metric==m & dat$scenario==s & dat$plot %in% common,c("plot","value")]
    z <- merge(z,meta,by.x="plot",by.y="plot_id",all.x=TRUE)
    stopifnot(!anyNA(z[c("age","landscape","county")]))
    z$landscape <- factor(z$landscape,levels=c("low","high"))
    z$county <- factor(z$county)
    mean_response <- if(nrow(z)) mean(z$value) else NA_real_
    sd_response <- if(nrow(z)>1) sd(z$value) else NA_real_
    record <- data.frame(metric=m,scenario=s,n=nrow(z),n_low=sum(z$landscape=="low"),
      n_high=sum(z$landscape=="high"),n_counties=nlevels(z$county),
      response_mean=mean_response,response_sd=sd_response,
      estimate=NA_real_,std_error=NA_real_,lower95=NA_real_,upper95=NA_real_,
      age_estimate=NA_real_,age_std_error=NA_real_,county_sd=NA_real_,
      singular=NA,converged=NA,status="not_fitted",warnings="",messages="",error="")
    warning_text <- character(); message_text <- character(); error_text <- ""
    if(nrow(z)<10 || !is.finite(sd_response) || sd_response<=0 || any(table(z$landscape)==0) || nlevels(z$county)<2) {
      record$status <- "insufficient_data_or_constant_response"
    } else {
      z$value_z <- (z$value-mean_response)/sd_response
      fit <- tryCatch(withCallingHandlers(
        lmer(value_z~log1p(age)+landscape+(1|county),data=z,REML=FALSE),
        warning=function(w){warning_text <<- c(warning_text,conditionMessage(w));invokeRestart("muffleWarning")},
        message=function(msg){message_text <<- c(message_text,conditionMessage(msg));invokeRestart("muffleMessage")}),
        error=function(err){error_text <<- conditionMessage(err);NULL})
      if(is.null(fit)) {
        record$status <- "fit_failed"
      } else {
        co <- coef(summary(fit))
        if("landscapehigh" %in% rownames(co)) {
          record$estimate <- co["landscapehigh","Estimate"]
          record$std_error <- co["landscapehigh","Std. Error"]
          record$lower95 <- record$estimate-qnorm(.975)*record$std_error
          record$upper95 <- record$estimate+qnorm(.975)*record$std_error
        }
        if("log1p(age)" %in% rownames(co)) {
          record$age_estimate <- co["log1p(age)","Estimate"]
          record$age_std_error <- co["log1p(age)","Std. Error"]
        }
        record$county_sd <- attr(VarCorr(fit)$county,"stddev")[1]
        record$singular <- isSingular(fit,tol=1e-4)
        conv <- fit@optinfo$conv
        conv_messages <- conv$lme4$messages
        convergence_only <- conv_messages[!grepl("boundary.*singular",conv_messages,ignore.case=TRUE)]
        record$converged <- isTRUE(all(conv$opt==0)) && !length(convergence_only)
        record$status <- if(!record$converged) "convergence_warning" else if(record$singular) "singular_fit" else "ok"
        if(length(conv_messages)) message_text <- c(message_text,conv_messages)
      }
    }
    record$warnings <- paste(unique(warning_text),collapse=" | ")
    record$messages <- paste(unique(message_text),collapse=" | ")
    record$error <- error_text
    models[[length(models)+1L]] <- record
  }
}
models <- do.call(rbind,models)
write.csv(models,file.path(resdir,"resolution_cover_mixed_models.csv"),row.names=FALSE)
excluded <- if(length(exclusions)) do.call(rbind,exclusions) else data.frame(metric=character(),plot=character(),reason=character())
write.csv(excluded,file.path(resdir,"resolution_model_exclusions.csv"),row.names=FALSE)
validity <- do.call(rbind,lapply(scenarios,function(s) {
  z <- dia[dia$scenario==s,]
  no_intake <- z$positive_demand_nodes_without_intake>0
  solver_error <- !is.na(z$flux_error) & nzchar(z$flux_error)
  data.frame(scenario=s,n_networks=nrow(z),energy_valid=sum(z$energy_valid),energy_invalid=sum(!z$energy_valid),
    no_intake_networks=sum(no_intake),solver_error_networks=sum(solver_error),
    both_no_intake_and_solver_error=sum(no_intake & solver_error),
    other_invalid_networks=sum(!z$energy_valid & !no_intake & !solver_error))
}))
write.csv(validity,file.path(resdir,"resolution_energy_validity_summary.csv"),row.names=FALSE)


source(file.path(root,"code","build_resolution_figure.R"))
build_resolution_figure(root)

source(file.path(root,"code","plot_resolution_sensitivity.R"))
plot_info <- plot_resolution_sensitivity(root)
fine_invalid <- plot_info$fine_invalid
fine_total <- plot_info$fine_total
facts <- list(
  scope=paste0("Exploratory size-splitting scenarios for thirteen consistently defined reconstruction metrics. Fine-resolution energetics invalid in ",fine_invalid,"/",fine_total," plots; valid-subset results cannot establish overall robustness. No recovery-time refitting or complete historical 16-metric reproduction."),
  invalid_energy=validity,
  rank_summary=aggregate(spearman_rho~scenario,paired,function(x)c(min=min(x),median=median(x),max=max(x))),
  NG_ED_direction=as.data.frame(table(contrasts$scenario,contrasts$direction)),
  model_status=as.data.frame(table(models$scenario,models$status)),
  formula="scale(metric) ~ log1p(age) + landscape + (1 | county); ML; common valid AG plots per metric",
  figure="figures/Food_web_resolution_sensitivity.pdf"
)
jsonlite::write_json(facts,file.path(resdir,"resolution_summary.json"),pretty=TRUE,auto_unbox=TRUE,na="null")
cat("Created comparisons for",length(metric_order),"metrics and",length(scenarios),"scenarios.\n")
print(validity)
print(paired[c("metric","scenario","n_common","spearman_rho","median_relative_change_pct")])
print(table(models$scenario,models$status))
