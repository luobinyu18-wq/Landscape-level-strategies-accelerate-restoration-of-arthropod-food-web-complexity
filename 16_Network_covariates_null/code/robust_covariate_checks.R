#!/usr/bin/env Rscript



suppressPackageStartupMessages(library(lme4))
script_arg <- commandArgs(FALSE)[grepl('^--file=', commandArgs(FALSE))][1]
script <- gsub('~+~', ' ', sub('^--file=', '', script_arg), fixed=TRUE)
root <- normalizePath(file.path(dirname(script), '..'), mustWork=TRUE)
dir.create(file.path(root, 'results'), showWarnings=FALSE, recursive=TRUE)
dir.create(file.path(root, 'results/diagnostics'), showWarnings=FALSE, recursive=TRUE)
fits <- readRDS(file.path(root, 'results', 'covariate_models.rds'))
analysis_data <- read.csv(file.path(root, 'results', 'restored_analysis_data.csv'))
stopifnot(nrow(analysis_data)==50L, !anyDuplicated(analysis_data$plot_id),
          length(unique(analysis_data$county))==6L)

prepare_design <- function(X) {
  qq <- qr(X)
  if(qq$rank != ncol(X)) stop('Rank-deficient model in robust checks')
  H <- rowSums(qr.Q(qq)^2)
  if(any(H >= 1 - 1e-10)) stop('Unit leverage prevents HC3 calculation')
  list(X=X, qr=qq, inverse=qr.coef(qq, diag(nrow(X))), leverage=H)
}
hc3_fit <- function(design, y) {
  beta <- drop(design$inverse %*% y)
  names(beta) <- colnames(design$X)
  residual <- as.numeric(y - design$X %*% beta)
  weighted_inverse <- sweep(design$inverse, 2,
    residual / (1 - design$leverage), '*')
  V <- tcrossprod(weighted_inverse)
  dimnames(V) <- list(names(beta), names(beta))
  list(beta=beta, vcov=V, residual=residual)
}
wald_F <- function(obj, focal) {
  b <- obj$beta[focal]
  V <- obj$vcov[focal, focal, drop=FALSE]
  if(!all(is.finite(V)) || rcond(V)<1e-12)
    stop('Singular focal HC3 covariance in joint test')
  drop(t(b) %*% solve(V, b)) / length(focal)
}

specs <- rbind(
  expand.grid(response=c('consumer_nodes','log_links','connectance',
    'SCC_fraction','modularity','NODF'), model=c('Baseline','Community'),
    stringsAsFactors=FALSE),
  expand.grid(response=c('SCC_fraction','modularity','NODF'),
    model=c('Community_connectance','Network_abundance_connectance'),
    stringsAsFactors=FALSE))
specs$analysis <- 'observed'
specs$endpoint <- ''
specs$fit_key <- paste('observed',specs$response,specs$model,'fixed',sep='__')
null_fits_path <- file.path(root,'results','null_effect_models.rds')
if(file.exists(null_fits_path)) {
  null_fits <- readRDS(null_fits_path)
  null_specs <- expand.grid(response=c('SCC_proportion','undirected_modularity','NODF'),
    model=c('Baseline','Community'),endpoint=c('SES','deviation'),
    stringsAsFactors=FALSE)
  null_specs$analysis <- paste0('null_',null_specs$endpoint)
  original_keys <- paste(null_specs$response,null_specs$endpoint,null_specs$model,'fixed',sep='__')
  null_specs$fit_key <- paste0('null__',original_keys)
  for(k in seq_len(nrow(null_specs))) fits[[null_specs$fit_key[k]]] <- null_fits[[original_keys[k]]]
  specs <- rbind(specs,null_specs[,names(specs)])
}
focal <- c('cover_z','age_z:cover_z')
coefficients <- joint <- checks <- draws <- list()
have_sandwich <- requireNamespace('sandwich', quietly=TRUE)
for(i in seq_len(nrow(specs))) {
  response <- specs$response[i]
  model <- specs$model[i]
  analysis <- specs$analysis[i]
  endpoint <- specs$endpoint[i]
  key <- specs$fit_key[i]
  fit <- fits[[key]]
  if(is.null(fit) || !inherits(fit, 'lm')) stop('Missing county-fixed model: ', key)
  frame <- model.frame(fit)
  X <- model.matrix(fit)
  y <- model.response(frame)
  counties <- droplevels(factor(frame$county))
  stopifnot(length(y)<=50L, length(y)>=30L, nlevels(counties)==6L,
    all(focal %in% colnames(X)), all(is.finite(y)), all(is.finite(X)))
  if(analysis=='observed') stopifnot(length(y)==50L)
  design <- prepare_design(X)
  robust <- hc3_fit(design,y)
  stopifnot(isTRUE(all.equal(unname(robust$beta), unname(coef(fit)),
    tolerance=1e-10)))
  comparison_error <- NA_real_
  if(have_sandwich) {
    independent <- sandwich::vcovHC(fit, type='HC3')
    comparison_error <- max(abs(robust$vcov - independent))
    stopifnot(isTRUE(all.equal(unname(robust$vcov), unname(independent),
      tolerance=1e-9)))
  }
  
  
  B <- solve(crossprod(X))
  meat <- crossprod(X, sweep(X,1,robust$residual^2 /
    (1-design$leverage)^2,'*'))
  independent_manual <- B %*% meat %*% B
  algebra_error <- max(abs(robust$vcov - independent_manual))
  stopifnot(isTRUE(all.equal(unname(robust$vcov),
    unname(independent_manual), tolerance=1e-9)))
  se <- sqrt(diag(robust$vcov))
  residual_df <- df.residual(fit)
  critical <- qt(.975,residual_df)
  coefficients[[i]] <- data.frame(analysis, endpoint, response, model,
    county_spec='fixed', covariance='HC3', term=names(robust$beta),
    estimate=robust$beta, std_error=se, df=residual_df,
    conf_low=robust$beta-critical*se, conf_high=robust$beta+critical*se,
    statistic=robust$beta/se,
    p_value=2*pt(abs(robust$beta/se),residual_df,lower.tail=FALSE),
    n=length(y), interval='Approximate t interval with lm residual df',
    row.names=NULL)
  observed_F <- wald_F(robust,focal)
  p_HC3 <- pf(observed_F, length(focal), residual_df, lower.tail=FALSE)

  
  
  
  X0 <- X[,!colnames(X) %in% focal,drop=FALSE]
  design0 <- prepare_design(X0)
  beta0 <- drop(design0$inverse %*% y)
  fitted0 <- drop(X0 %*% beta0)
  residual0 <- (y-fitted0) / sqrt(1-design0$leverage)
  G <- nlevels(counties)
  signs <- as.matrix(expand.grid(rep(list(c(-1,1)),G)))
  colnames(signs) <- levels(counties)
  bootstrap_F <- vapply(seq_len(nrow(signs)), function(b) {
    yb <- fitted0 + residual0 * signs[b, as.integer(counties)]
    wald_F(hc3_fit(design,yb),focal)
  }, numeric(1))
  stopifnot(nrow(signs)==64L, all(is.finite(bootstrap_F)))
  
  
  tail_count <- sum(bootstrap_F >= observed_F - 1e-10)
  p_wild <- tail_count / nrow(signs)
  pair_symmetry_error <- max(abs(bootstrap_F-rev(bootstrap_F)))
  stopifnot(pair_symmetry_error < 1e-7)
  joint[[i]] <- data.frame(analysis,endpoint,response,model,county_spec='fixed',
    test='cover plus age-by-cover',covariance='HC3',F=observed_F,
    df1=length(focal),df2=residual_df,p_HC3=p_HC3,
    p_wild_county_sign=p_wild,n=length(y),counties=G,
    sign_patterns=nrow(signs),tail_patterns=tail_count,
    wild_studentization='HC3 joint Wald F',
    wild_residual_adjustment='HC2 from restricted fit',
    interpretation='Supplementary approximate sensitivity with six counties')
  draws[[i]] <- cbind(data.frame(analysis,endpoint,response,model,pattern=seq_len(nrow(signs)),
    bootstrap_F=bootstrap_F,observed_F=observed_F),
    setNames(as.data.frame(signs),paste0('county_',levels(counties))))
  checks[[i]] <- data.frame(analysis,endpoint,response,model,n=length(y),rank=ncol(X),
    residual_df=residual_df,max_leverage=max(design$leverage),
    max_restricted_leverage=max(design0$leverage),
    hc3_vs_sandwich_max_abs_error=comparison_error,
    hc3_vs_bread_meat_max_abs_error=algebra_error,
    wild_sign_pair_symmetry_error=pair_symmetry_error,
    all_64_patterns=TRUE,all_finite=TRUE)
}
co <- do.call(rbind,coefficients)
jo <- do.call(rbind,joint)
co$p_BH <- NA_real_
for(ii in split(seq_len(nrow(co)),interaction(co$analysis,co$model,co$term,drop=TRUE)))
  co$p_BH[ii] <- p.adjust(co$p_value[ii],method='BH')
jo$p_HC3_BH <- jo$p_wild_county_sign_BH <- NA_real_
for(ii in split(seq_len(nrow(jo)),interaction(jo$analysis,jo$model,drop=TRUE))) {
  jo$p_HC3_BH[ii] <- p.adjust(jo$p_HC3[ii],method='BH')
  jo$p_wild_county_sign_BH[ii] <- p.adjust(jo$p_wild_county_sign[ii],method='BH')
}
write.csv(co[co$analysis=='observed',],file.path(root,'results','robust_covariate_coefficients.csv'),row.names=FALSE)
write.csv(jo[jo$analysis=='observed',],file.path(root,'results','robust_covariate_joint_tests.csv'),row.names=FALSE)
if(any(co$analysis!='observed')) {
  null_co <- co[co$analysis!='observed',]; null_co$metric <- null_co$response
  null_jo <- jo[jo$analysis!='observed',]; null_jo$metric <- null_jo$response
  write.csv(null_co,file.path(root,'results','null_robust_covariate_coefficients.csv'),row.names=FALSE)
  write.csv(null_jo,file.path(root,'results','null_robust_covariate_joint_tests.csv'),row.names=FALSE)
}
write.csv(do.call(rbind,checks),file.path(root,'results/diagnostics','robust_covariate_checks.csv'),row.names=FALSE)
write.csv(do.call(rbind,draws),file.path(root,'results/diagnostics','robust_wild_cluster_statistics.csv'),row.names=FALSE)
input_files <- file.path(root,'results',c('covariate_models.rds','restored_analysis_data.csv'))
if(file.exists(null_fits_path)) input_files <- c(input_files,null_fits_path)
write.csv(data.frame(file=basename(input_files),md5=unname(tools::md5sum(input_files))),
  file.path(root,'results/diagnostics','robust_source_fingerprints.csv'),row.names=FALSE)
writeLines(c(
  'Scope: pre-specified county-fixed observed and, when available, null-effect models. Observed models use 50 restored plots and six counties; null models retain the original finite-response plot sample without treating simulations as replicates.',
  'HC3 covariance is computed with a QR-based influence matrix and verified against a separate bread-meat-bread calculation.',
  paste0('Independent sandwich::vcovHC(type="HC3") verification available: ',have_sandwich,'.'),
  'Coefficient intervals use approximate t critical values with lm residual degrees of freedom. Joint cover tests use approximate HC3 Wald F statistics with two numerator degrees of freedom.',
  'Restricted county-block wild-sign sensitivity imposes zero cover and age-by-cover coefficients, applies HC2 leverage adjustment to restricted residuals, and enumerates all 64 Rademacher county sign patterns.',
  'The bootstrap statistic is HC3-studentized. The reported tail fraction is the proportion of all 64 statistics at least as large as the observed statistic; no Monte Carlo plus-one correction is applied.',
  'Opposite sign patterns give the same quadratic statistic, yielding coarse probability support (normally steps of 2/64). Exhaustive enumeration is not an exact randomization test, and six counties limit inferential resolution.',
  'The county-sign analysis is a supplementary small-cluster sensitivity, not a guarantee of cluster-robust inference or causal identification. It does not refit the recovery model or assess robustness/AUC.',
  'Specifications are retained regardless of P values. BH adjustments are across response metrics within each model specification and focal term/test.',
  'HC3 reference: https://sandwich.r-forge.r-project.org/reference/vcovHC.html',
  'Wild-cluster reference: Cameron, Gelbach and Miller. Bootstrap-based improvements for inference with clustered errors. https://www.nber.org/papers/t0344',
  'Rademacher enumeration documentation: https://github.com/s3alfisc/fwildclusterboot/blob/master/NEWS.md'
),file.path(root,'results/diagnostics','robust_methods.txt'))
capture.output(sessionInfo(),file=file.path(root,'results/diagnostics','robust_session_info.txt'))
print(jo[,c('analysis','response','model','F','p_HC3','p_HC3_BH',
  'p_wild_county_sign','p_wild_county_sign_BH','tail_patterns')],row.names=FALSE)
