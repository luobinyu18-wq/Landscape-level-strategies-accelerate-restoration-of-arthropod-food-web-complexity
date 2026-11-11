prepare_recovery_inputs <- function(root) {
  root <- normalizePath(root,mustWork=TRUE)
  source_dir <- file.path(root,"sources")
  out <- file.path(root,"generated")
  dir.create(file.path(out,"inputs"),recursive=TRUE,showWarnings=FALSE)
  read_source <- function(name) read.csv(file.path(source_dir,name),check.names=FALSE,stringsAsFactors=FALSE)
  write_generated <- function(x,path) write.csv(x,file.path(out,path),row.names=FALSE)
  raw <- read_source("Recovery modelling.csv")
  codes <- c("B", "C", "D", "E", "F", "G", "H", "I", "J", "K", "M", "N", "O", "P", "Q", "R")
  source_columns <- c("Pollination", "PestC", "Canopy", "Canopy complexity", "Soil", "Soil complexity",
                      "Decomposition", "Fungi_channel", "Bacteria_channel", "SCCSize", "ES", "AS",
                      "Cd", "Modularity_louvain", "Nestedness", "AUC")
  anchors <- read_source("fixed_initial_values.csv")
  stopifnot(identical(anchors$attribute, codes))
  mapping <- data.frame(attribute = codes, label = anchors$label, source_name = source_columns,
                        raw_column = vapply(source_columns, function(n) min(which(names(raw) == n)), integer(1)),
                        response_column = vapply(source_columns, function(n) max(which(names(raw) == n)), integer(1)),
                        direction = ifelse(codes %in% c("M", "N", "P"), "inverse", "positive"))
  stopifnot(all(mapping$raw_column != mapping$response_column), nrow(raw) == 50L, ncol(raw) == 37L,
            !anyDuplicated(raw$NO), setequal(raw$NO, paste0("AG-", 1:50)),
            sum(raw$group == "B") == 22L, sum(raw$group == "A") == 28L)
  metadata <- read_source("plot_metadata.csv")
  cover <- read_source("restored_plot_attributes.csv")
  stopifnot(nrow(metadata) == 50L, !anyDuplicated(metadata$plot_id), nrow(cover) == 50L,
            !anyDuplicated(cover$NO), setequal(metadata$plot_id, raw$NO), setequal(cover$NO, raw$NO))
  md <- metadata[match(raw$NO, metadata$plot_id), ]
  cv <- cover[match(raw$NO, cover$NO), ]
  stopifnot(identical(as.numeric(md$age), as.numeric(raw$age)),
            identical(as.numeric(cv$Age), as.numeric(raw$age)),
            identical(as.numeric(md$county), as.numeric(cv$Block)), setequal(md$county, 1:6),
            max(abs(md$cover_percent - cv$All)) < 1e-10,
            all(md$landscape == ifelse(raw$group == "B", "high", "low")))
  cover_norm <- (cv$All - min(cv$All)) / (max(cv$All) - min(cv$All))
  stopifnot(max(abs(cover_norm - cv$Heterogeneity)) < 1e-12)
  mapping$stored_response_rule <- ifelse(mapping$direction == "inverse",
                                        "100 * stored rounded reference / raw value",
                                        "100 * raw value / stored rounded reference")
  write_generated(mapping, "attribute_mapping.csv")
  plot_mapping <- data.frame(plot_id = raw$NO, source_row = seq_len(nrow(raw)),
                             source_group = raw$group, landscape = md$landscape,
                             county = md$county, age = raw$age, cover_percent = cv$All,
                             normalized_cover = cv$Heterogeneity)
  write_generated(plot_mapping, "plot_mapping.csv")
  
  tables <- list()
  long_parts <- list()
  for (g in c("high", "low")) {
    idx <- which(md$landscape == g)
    cc <- anchors[[paste0("initial_", g)]]
    tables[[g]] <- do.call(rbind, lapply(seq_along(codes), function(j) {
      data.frame(age = raw$age[idx], group = codes[j], attribute = codes[j],
                 recovery = raw[[mapping$response_column[j]]][idx], a = 100 - cc[j], c = cc[j])
    }))
    long_parts[[g]] <- do.call(rbind, lapply(seq_along(codes), function(j) {
      data.frame(plot_id = raw$NO[idx], landscape = g, county = md$county[idx],
                 age = raw$age[idx], attribute = codes[j], attribute_index = as.integer(j),
                 response = raw[[mapping$response_column[j]]][idx], cover_percent = cv$All[idx])
    }))
  }
  names_out <- c(high = "byst.csv", low = "bystl.csv")
  csv_checks <- list()
  for (g in names(tables)) {
    write_generated(tables[[g]], names_out[[g]])
    generated <- read.csv(file.path(out, names_out[[g]]), stringsAsFactors = FALSE)
    original <- read_source(names_out[[g]])
    stopifnot(identical(names(generated), names(original)), nrow(generated) == nrow(original))
    csv_checks[[g]] <- do.call(rbind, lapply(names(original), function(field) {
      x <- generated[[field]]; y <- original[[field]]
      numeric_field <- is.numeric(x) && is.numeric(y)
      err <- if (numeric_field) max(abs(x - y)) else NA_real_
      ok <- if (numeric_field) is.finite(err) && err < 1e-12 else identical(x, y)
      data.frame(file = names_out[[g]], field = field, exact = identical(x, y),
                  max_absolute_difference = err, tolerance = if (numeric_field) 1e-12 else 0, pass = ok)
    }))
    stopifnot(all(csv_checks[[g]]$pass), identical(generated$recovery, original$recovery),
              identical(generated$age, original$age), identical(generated$attribute, original$attribute),
              identical(generated$c, original$c))
  }
  csv_checks <- do.call(rbind, csv_checks)
  long <- do.call(rbind, unname(long_parts)); rownames(long) <- NULL
  plots <- long[!duplicated(long$plot_id), c("plot_id", "landscape", "county", "age", "cover_percent")]
  cmat <- rbind(high = anchors$initial_high, low = anchors$initial_low)
  
  amat <- rbind(high = tables$high$a[match(codes, tables$high$attribute)],
                low = tables$low$a[match(codes, tables$low$attribute)])
  base_dat <- list(N = as.integer(nrow(long)), J = as.integer(length(codes)), G = 2L, K = 6L,
                   attribute = as.integer(long$attribute_index), landscape = match(long$landscape, c("high", "low")),
                   county = as.integer(long$county), age = as.integer(long$age), y = as.numeric(long$response),
                   a = amat, c = cmat, county_prior_scale = .5)
  ng <- read_source("intact_plot_values.csv")
  stopifnot(nrow(ng) == 10L, !anyDuplicated(ng$plot_id), setequal(ng$plot_id, paste0("NG-", 1:10)))
  ng <- ng[match(paste0("NG-", 1:10), ng$plot_id), ]
  means <- unname(vapply(ng[, codes], mean, numeric(1)))
  sds <- unname(vapply(ng[, codes], sd, numeric(1)))
  stopifnot(all(is.finite(means)), all(means > 0), all(sds > 0))
  lc <- read_source("intact_landscape.csv")
  lc <- lc[match(ng$plot_id,lc$plot_id),]
  cutoff <- mean(range(plots$cover_percent))
  stopifnot(identical(lc$plot_id,ng$plot_id),!anyDuplicated(lc$plot_id),
    max(abs(lc$cover_percent-rowSums(lc[,c("Nature","Shrub","River")])))<1e-10)
  lc$landscape <- ifelse(lc$cover_percent>=cutoff,"high","low")
  ns <- as.integer(table(factor(lc$landscape,levels=c("high","low"))))
  stopifnot(identical(ns,c(4L,6L)))
  common_mean <- vapply(ng[,codes],mean,numeric(1))
  dat <- base_dat[names(base_dat)!="a"]
  dat$reference_location <- dat$reference_scale <- matrix(NA_real_,2,length(codes))
  dat$reference_df <- ns-1L
  dat$inverse <- as.integer(codes %in% c("M","N","P"))
  references <- list()
  for(g in 1:2) for(j in seq_along(codes)) {
    vals <- ng[lc$landscape==c("high","low")[g],codes[j]]
    m <- mean(vals);sdg <- sd(vals)
    stopifnot(m>0,sdg>0)
    center <- m/common_mean[j];scale <- sdg/sqrt(ns[g])/common_mean[j]
    dat$reference_location[g,j] <- center;dat$reference_scale[g,j] <- scale
    lo <- if(dat$inverse[j])0 else dat$c[g,j]/100
    hi <- if(dat$inverse[j])100/dat$c[g,j] else Inf
    mass <- pt((hi-center)/scale,df=ns[g]-1)-pt((lo-center)/scale,df=ns[g]-1)
    references[[length(references)+1]] <- data.frame(landscape=c("high","low")[g],attribute=codes[j],
      label=anchors$label[j],n=ns[g],AIG_raw_mean=m,AIG_raw_SD=sdg,common_raw_mean=common_mean[j],
      mean_t_scale_raw=sdg/sqrt(ns[g]),reference_location=center,reference_scale=scale,reference_df=ns[g]-1,
      direction=ifelse(dat$inverse[j],"inverse","positive"),initial=dat$c[g,j],
      reference_only_U_at_raw_mean=if(dat$inverse[j])100/center else 100*center,
      reference_excluded_probability=1-mass)
  }
  ref <- do.call(rbind,references)
  rebuilt <- list(base_setup=list(data=base_dat,long=long,plots=plots,codes=codes,labels=anchors$label,
                                  source_hashes=character()),data=dat,reference_summary=ref,
                  intact_landscape=lc,common_raw_mean=common_mean,cutoff_percent=cutoff)
  current <- readRDS(file.path(root,"inputs/setup.rds"))
  for(nm in names(dat)) stopifnot(isTRUE(all.equal(dat[[nm]],current$data[[nm]],tolerance=1e-12)))
  stopifnot(identical(dat$y,current$data$y),identical(dat$c,current$data$c),
    identical(dat$landscape,current$data$landscape),identical(dat$county,current$data$county),
    identical(dat$age,current$data$age),identical(dat$attribute,current$data$attribute))
  saveRDS(rebuilt,file.path(out,"inputs/setup.rds"))
  write_generated(long,"inputs/restored_model_inputs.csv")
  write_generated(plots,"inputs/restored_plot_metadata.csv")
  write_generated(ref,"inputs/intact_reference_by_landscape.csv")
  write_generated(lc,"inputs/intact_landscape.csv")
  write_generated(ng,"inputs/intact_plot_values.csv")
  invisible(rebuilt)
}
