#!/usr/bin/env Rscript


suppressPackageStartupMessages({library(lme4);library(lmerTest);library(digest)})
args <- commandArgs(trailingOnly=TRUE)
if(length(args) && !identical(args,'--check-inputs')) stop('Only --check-inputs is accepted')
sarg <- commandArgs(FALSE)[grepl('^--file=',commandArgs(FALSE))][1]
script <- gsub('~+~',' ',sub('^--file=','',sarg),fixed=TRUE)
root <- normalizePath(file.path(dirname(script),'..'),mustWork=TRUE)
latest <- dirname(dirname(root))
previous <- file.path(latest,'16_Network_covariates_null')
original <- dirname(root)
auc_dir <- file.path(root,'results','original_auc')
paths <- c(auc=file.path(auc_dir,'plot_scenario_auc.csv'),
  settings=file.path(auc_dir,'auc_simulation_summary.csv'),
  auc_fingerprints=file.path(auc_dir,'input_fingerprints.csv'),
  covariates=file.path(previous,'inputs','plot_covariates.csv'),
  network_metrics=file.path(previous,'results','network_metrics.csv'),
  network_fingerprints=file.path(previous,'inputs/runtime_metadata','null_input_fingerprints.csv'),
  raw_manifest=file.path(previous,'inputs/runtime_metadata','preparation_source_manifest.json'))
if(!all(file.exists(paths))) stop('Missing formal inputs: ',paste(names(paths)[!file.exists(paths)],collapse=', '))
sha_before <- vapply(paths,function(p)digest(file=p,algo='sha256'),character(1))
auc <- read.csv(paths['auc'],check.names=FALSE)
settings <- read.csv(paths['settings'],check.names=FALSE)
covariates <- read.csv(paths['covariates'],check.names=FALSE)
network <- read.csv(paths['network_metrics'],check.names=FALSE)
network_hashes <- read.csv(paths['network_fingerprints'],check.names=FALSE)
auc_hashes <- read.csv(paths['auc_fingerprints'],check.names=FALSE)
helper <- new.env(parent=globalenv())
sys.source(file.path(original,'code','common.R'),envir=helper)
current_hashes <- helper$input_fingerprints(original)
plot_ids <- helper$expected_plot_ids()
scenarios <- c('fixed_rewiring','fixed_extinction')
grid <- helper$parameter_grid()
stopifnot(nrow(auc)==140L,!anyDuplicated(paste(auc$plot_id,auc$scenario)),
  setequal(auc$scenario,scenarios),setequal(auc$plot_id,plot_ids),
  nrow(covariates)==70L,nrow(network)==70L,!anyDuplicated(covariates$plot_id),
  !anyDuplicated(network$plot_id),setequal(covariates$plot_id,plot_ids),
  setequal(network$plot_id,plot_ids),nrow(settings)==1750L,
  all(auc$nsim_per_setting>=1000L),all(settings$nsim>=1000L),
  all(auc$random_mean>=0 & auc$random_mean<=1),
  all(is.finite(auc$random_mean)),all(auc$mcse>=0),all(is.finite(auc$mcse)),
  !anyDuplicated(network_hashes$plot_id),!anyDuplicated(auc_hashes$plot_id),
  setequal(network_hashes$plot_id,plot_ids),setequal(auc_hashes$plot_id,plot_ids))
for(field in c('matrix_md5','biomass_md5')) {
  stopifnot(identical(network_hashes[[field]][match(plot_ids,network_hashes$plot_id)],
    current_hashes[[field]][match(plot_ids,current_hashes$plot_id)]))
}
for(field in c('matrix_md5','biomass_md5','algorithm_md5','metadata_md5')) {
  stopifnot(identical(auc_hashes[[field]][match(plot_ids,auc_hashes$plot_id)],
    current_hashes[[field]][match(plot_ids,current_hashes$plot_id)]),
    identical(settings[[field]],current_hashes[[field]][match(settings$plot_id,current_hashes$plot_id)]))
}
if(!requireNamespace('jsonlite',quietly=TRUE)) stop('jsonlite is required to verify the source manifest')
raw_manifest <- jsonlite::fromJSON(paths['raw_manifest'])
for(i in seq_len(nrow(raw_manifest))) {
  p <- file.path(latest,raw_manifest$path[i])
  stopifnot(file.exists(p),identical(digest(file=p,algo='sha256'),raw_manifest$sha256[i]))
}
source_groups <- helper$plot_groups(original)
stopifnot(identical(as.character(auc$landscape_group),unname(source_groups[auc$plot_id])))
summary_checks <- list()
for(i in seq_len(nrow(auc))) {
  a <- auc[i,]
  ss <- settings[settings$plot_id==a$plot_id & settings$scenario==a$scenario,]
  gg <- grid[grid$scenario==a$scenario,]
  stopifnot(nrow(ss)==nrow(gg),nrow(ss)==a$n_parameter_settings,
    !anyDuplicated(ss$parameter),
    all(ss$nsim==a$nsim_per_setting))
  ix <- vapply(ss$parameter,function(v)which.min(abs(gg$parameter-v)),integer(1))
  stopifnot(!anyDuplicated(ix),all(abs(ss$parameter-gg$parameter[ix])<1e-12),
    all(abs(ss$rewiring_prob-gg$rewiring_prob[ix])<1e-12),
    all(abs(ss$extinction_threshold-gg$extinction_threshold[ix])<1e-12))
  e <- mean(ss$random_mean)
  mcse <- sqrt(sum(ss$random_sd^2/ss$nsim))/nrow(ss)
  stopifnot(abs(e-a$random_mean)<1e-12,abs(mcse-a$mcse)<1e-12)
  summary_checks[[i]] <- data.frame(plot_id=a$plot_id,scenario=a$scenario,
    settings=nrow(ss),replicates_per_setting=a$nsim_per_setting,
    auc_summary_difference=e-a$random_mean,mcse_summary_difference=mcse-a$mcse)
}
joined <- merge(auc,merge(covariates,network,by='plot_id',sort=FALSE),
  by='plot_id',all.x=TRUE,sort=FALSE)
stopifnot(nrow(joined)==140L,!anyDuplicated(paste(joined$plot_id,joined$scenario)))
rest <- joined[grepl('^AG-',joined$plot_id),]
rest <- rest[order(match(rest$scenario,scenarios),as.integer(sub('AG-','',rest$plot_id))),]
rest$county <- factor(rest$county)
rest$SCC_fraction <- rest$SCC_proportion
rest$modularity <- rest$undirected_modularity
stopifnot(nrow(rest)==100L,nlevels(rest$county)==6L,
  all(table(rest$scenario)==50L),!anyNA(rest[c('county','age','cover_percent',
  'taxon_richness','abundance_total','consumer_nodes','connectance','SCC_fraction','modularity','NODF')]),
  all(rest$age>0),all(rest$taxon_richness>0),all(rest$abundance_total>0))
base50 <- rest[rest$scenario==scenarios[1],]
transformations <- list(age_z=log1p(base50$age),cover_z=base50$cover_percent,
  richness_z=log(base50$taxon_richness),abundance_z=log(base50$abundance_total),
  nodes_z=base50$consumer_nodes,connectance_z=base50$connectance,
  SCC_fraction_z=base50$SCC_fraction,modularity_z=base50$modularity,NODF_z=base50$NODF)
scaling <- data.frame(variable=names(transformations),
  center=vapply(transformations,mean,numeric(1)),scale=vapply(transformations,sd,numeric(1)))
stopifnot(all(scaling$scale>0))
for(nm in names(transformations)) {
  value <- as.numeric(scale(transformations[[nm]]))
  rest[[nm]] <- value[match(rest$plot_id,base50$plot_id)]
}
response_scaling <- do.call(rbind,lapply(scenarios,function(sc) {
  yy <- rest$random_mean[rest$scenario==sc]
  stopifnot(sd(yy)>0)
  data.frame(scenario=sc,center=mean(yy),scale=sd(yy),n=length(yy))
}))
rest$AUC_z <- (rest$random_mean-response_scaling$center[match(rest$scenario,response_scaling$scenario)])/
  response_scaling$scale[match(rest$scenario,response_scaling$scenario)]
if('--check-inputs' %in% args) {
  cat('Verified 140 plot/scenario summaries, all formal settings, source hashes, and 50 restored plots per scenario.\n')
  quit(save='no',status=0L)
}
for(folder in c('results','results/diagnostics')) dir.create(file.path(root,folder),recursive=TRUE,showWarnings=FALSE)
write_table <- function(x,folder,name)write.csv(x,file.path(root,folder,name),row.names=FALSE)
write_table(joined,'results','joined_plot_scenario_data.csv')
write_table(rest,'results','restored_analysis_data.csv')
write_table(scaling,'results','predictor_scaling.csv')
write_table(response_scaling,'results','response_scaling.csv')
write_table(do.call(rbind,summary_checks),'results/diagnostics','model_auc_summary_checks.csv')
write.csv(cor(rest[rest$scenario==scenarios[1],names(transformations)]),
  file.path(root,'results/diagnostics','model_covariate_correlations.csv'))
landscape_specs <- c(Baseline='age_z * cover_z',
  Community='age_z * cover_z + richness_z + abundance_z',
  Community_connectance='age_z * cover_z + richness_z + abundance_z + connectance_z',
  Network_abundance_connectance='age_z * cover_z + nodes_z + abundance_z + connectance_z',
  Full_size='age_z * cover_z + richness_z + abundance_z + nodes_z + connectance_z')
architecture_specs <- c(Baseline='age_z * cover_z + structure_z',
  Community_connectance='age_z * cover_z + richness_z + abundance_z + connectance_z + structure_z',
  Network_abundance_connectance='age_z * cover_z + nodes_z + abundance_z + connectance_z + structure_z')
specs <- do.call(rbind,lapply(scenarios,function(sc) rbind(
  data.frame(scenario=sc,analysis='landscape',model=names(landscape_specs),
    focal='',rhs=unname(landscape_specs)),
  do.call(rbind,lapply(c('SCC_fraction','modularity','NODF'),function(foc)
    data.frame(scenario=sc,analysis='architecture',model=names(architecture_specs),
      focal=foc,rhs=unname(architecture_specs)))))))
write_table(specs,'results/diagnostics','model_specifications.csv')
coef_rows <- diagnostic_rows <- vif_rows <- residual_rows <- cover_tests <- structure_tests <- list()
hc3_coefs <- hc3_cover <- hc3_structure <- robust_checks <- wild_statistics <- list()
fits <- list(); model_data <- list()
zcols <- names(transformations)
bind_id <- function(id,...) {
  values<-data.frame(...,check.names=FALSE,row.names=NULL)
  identifiers<-id[rep(1L,nrow(values)),,drop=FALSE]
  rownames(identifiers)<-NULL
  cbind(identifiers,values)
}

qr_design <- function(X) {
  qq <- qr(X)
  if(qq$rank<ncol(X))stop('Rank deficient design')
  hh <- rowSums(qr.Q(qq)^2)
  if(any(hh>=1-1e-10))stop('Unit leverage prevents HC3')
  list(X=X,inverse=qr.coef(qq,diag(nrow(X))),leverage=hh)
}
hc3 <- function(design,y) {
  b <- drop(design$inverse%*%y);names(b)<-colnames(design$X)
  e <- as.numeric(y-design$X%*%b)
  V <- tcrossprod(sweep(design$inverse,2,e/(1-design$leverage),'*'))
  dimnames(V)<-list(names(b),names(b))
  list(beta=b,vcov=V,residual=e)
}
wald <- function(obj,focal) {
  b<-obj$beta[focal];V<-obj$vcov[focal,focal,drop=FALSE]
  if(rcond(V)<1e-12)stop('Singular focal covariance')
  drop(t(b)%*%solve(V,b))/length(focal)
}
wild_test <- function(design,y,county,focal,observed) {
  X0<-design$X[,!colnames(design$X)%in%focal,drop=FALSE]
  d0<-qr_design(X0);f0<-drop(X0%*%(d0$inverse%*%y))
  e0<-(y-f0)/sqrt(1-d0$leverage)
  signs<-as.matrix(expand.grid(rep(list(c(-1,1)),nlevels(county))))
  vals<-vapply(seq_len(nrow(signs)),function(i)
    wald(hc3(design,f0+e0*signs[i,as.integer(county)]),focal),numeric(1))
  stopifnot(length(vals)==64L,all(is.finite(vals)),max(abs(vals-rev(vals)))<1e-7)
  n_tail<-sum(vals>=observed-1e-10)
  list(p=n_tail/64,tail=n_tail,values=vals,signs=signs,
    max_restricted_leverage=max(d0$leverage))
}
joint_test <- function(fit,focal) {
  ismixed<-inherits(fit,'merMod')
  b<-if(ismixed)fixef(fit)else coef(fit)
  L<-matrix(0,length(focal),length(b),dimnames=list(NULL,names(b)))
  for(j in seq_along(focal))L[j,focal[j]]<-1
  if(ismixed) {
    tt<-lmerTest::contestMD(fit,L,ddf='Satterthwaite')
    list(F=tt[['F value']],df1=tt$NumDF,df2=tt$DenDF,p_value=tt[['Pr(>F)']])
  } else {
    Fv<-wald(list(beta=b,vcov=vcov(fit)),focal)
    list(F=Fv,df1=length(focal),df2=df.residual(fit),
      p_value=pf(Fv,length(focal),df.residual(fit),lower.tail=FALSE))
  }
}

for(i in seq_len(nrow(specs))) {
  sp<-specs[i,]; dd<-rest[rest$scenario==sp$scenario,]
  if(sp$analysis=='architecture')dd$structure_z<-dd[[paste0(sp$focal,'_z')]]
  stopifnot(nrow(dd)==50L,!anyDuplicated(dd$plot_id))
  for(cs in c('random','fixed')) {
    id<-sp[c('scenario','analysis','model','focal')];id$county_spec<-cs
    key<-paste(sp$scenario,sp$analysis,sp$model,ifelse(sp$focal=='','none',sp$focal),cs,sep='__')
    form<-as.formula(paste('AUC_z ~',sp$rhs,if(cs=='random')'+ (1|county)'else'+ county'))
    warnings<-character()
    fit<-withCallingHandlers(if(cs=='random')lmerTest::lmer(form,dd,REML=FALSE,
      control=lmerControl(optimizer='bobyqa',optCtrl=list(maxfun=2e5)))else lm(form,dd),
      warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
    stopifnot(nobs(fit)==50L)
    
    
    if(cs=='fixed')fit$call$formula<-form else fit@call$formula<-form
    fits[[key]]<-fit;model_data[[key]]<-dd
    sm<-coef(summary(fit));df<-if(cs=='random')sm[,'df']else rep(df.residual(fit),nrow(sm))
    coef_rows[[key]]<-bind_id(id,data.frame(term=rownames(sm),estimate=sm[,1],std_error=sm[,2],
      df=df,conf_low=sm[,1]-qt(.975,df)*sm[,2],conf_high=sm[,1]+qt(.975,df)*sm[,2],
      statistic=sm[,ncol(sm)-1],p_value=sm[,ncol(sm)],n=50L,row.names=NULL))
    X<-if(cs=='random')getME(fit,'X')else model.matrix(fit)
    predictors<-X[,colnames(X)!='(Intercept)',drop=FALSE]
    substantive<-which(!grepl('^county',colnames(predictors)))
    vv<-vapply(substantive,function(j) {
      if(ncol(predictors)==1)return(1)
      r2<-summary(lm(predictors[,j]~predictors[,-j,drop=FALSE]))$r.squared
      if(r2>=1-1e-12)Inf else 1/(1-r2)
    },numeric(1))
    vif_rows[[key]]<-bind_id(id,data.frame(term=colnames(predictors)[substantive],VIF=vv))
    rr<-residuals(fit);ff<-fitted(fit)
    leverage<-if(cs=='fixed')hatvalues(fit)else rep(NA_real_,nrow(dd))
    cooks<-if(cs=='fixed')cooks.distance(fit)else rep(NA_real_,nrow(dd))
    max_dfbeta<-if(cs=='fixed')apply(abs(dfbetas(fit)),1,max)else rep(NA_real_,nrow(dd))
    diagnostic_rows[[key]]<-bind_id(id,data.frame(n=50L,counties=6L,
      singular=if(cs=='random')isSingular(fit)else NA,
      county_sd=if(cs=='random')attr(VarCorr(fit)$county,'stddev')[1]else NA,
      sigma=sigma(fit),AIC=AIC(fit),max_VIF=max(vv),
      max_leverage=if(cs=='fixed')max(leverage)else NA_real_,
      max_Cook_distance=if(cs=='fixed')max(cooks)else NA_real_,
      max_Cook_plot=if(cs=='fixed')dd$plot_id[which.max(cooks)]else'',
      max_abs_DFBETA=if(cs=='fixed')max(max_dfbeta)else NA_real_,
      residual_shapiro_p=shapiro.test(rr)$p.value,
      absolute_residual_fitted_spearman_p=suppressWarnings(cor.test(abs(rr),ff,method='spearman',exact=FALSE)$p.value),
      warning=paste(unique(warnings),collapse='; '),
      convergence=if(cs=='random')paste(fit@optinfo$conv$lme4$messages,collapse='; ')else''))
    residual_rows[[key]]<-bind_id(id,data.frame(plot_id=dd$plot_id,observed=dd$AUC_z,
      auc_raw=dd$random_mean,fitted=ff,residual=rr,
      leverage=leverage,Cook_distance=cooks,max_abs_DFBETA=max_dfbeta))
    cover_tests[[key]]<-bind_id(id,data.frame(test='cover plus age-by-cover',
      as.data.frame(joint_test(fit,c('cover_z','age_z:cover_z'))),n=50L))
    if(sp$analysis=='architecture')structure_tests[[key]]<-bind_id(id,
      data.frame(test='structure_z',as.data.frame(joint_test(fit,'structure_z')),n=50L))
    if(cs=='fixed') {
      des<-qr_design(X);y<-model.response(model.frame(fit));rb<-hc3(des,y)
      stopifnot(isTRUE(all.equal(unname(rb$beta),unname(coef(fit)),tolerance=1e-9)))
      reference<-sandwich::vcovHC(fit,type='HC3')
      error<-max(abs(rb$vcov-reference))
      stopifnot(error<1e-10)
      se<-sqrt(diag(rb$vcov));rdf<-df.residual(fit)
      hc3_coefs[[key]]<-bind_id(id,data.frame(term=names(rb$beta),estimate=rb$beta,
        std_error=se,df=rdf,conf_low=rb$beta-qt(.975,rdf)*se,
        conf_high=rb$beta+qt(.975,rdf)*se,statistic=rb$beta/se,
        p_value=2*pt(abs(rb$beta/se),rdf,lower.tail=FALSE),n=50L,
        covariance='HC3',interval='Approximate t interval with lm residual df',row.names=NULL))
      tests<-list(cover=c('cover_z','age_z:cover_z'))
      if(sp$analysis=='architecture')tests$structure<-'structure_z'
      for(tn in names(tests)) {
        focal_terms<-tests[[tn]];Fv<-wald(rb,focal_terms)
        wt<-wild_test(des,y,dd$county,focal_terms,Fv)
        jr<-bind_id(id,data.frame(test=tn,F=Fv,df1=length(focal_terms),df2=rdf,
          p_HC3=pf(Fv,length(focal_terms),rdf,lower.tail=FALSE),
          p_wild_county_sign=wt$p,n=50L,counties=6L,sign_patterns=64L,
          tail_patterns=wt$tail,covariance='HC3',
          wild_tail_description=if(wt$tail==0L)'No exceedances among 64 patterns; do not interpret as zero underlying P value'else paste(wt$tail,'of 64 patterns'),
          wild_studentization='HC3 Wald F',wild_residual_adjustment='restricted HC2'))
        if(tn=='cover')hc3_cover[[key]]<-jr else hc3_structure[[key]]<-jr
        wild_statistics[[paste(key,tn,sep='__')]]<-bind_id(id,
          data.frame(test=tn,pattern=seq_len(64),bootstrap_F=wt$values,observed_F=Fv),
          setNames(as.data.frame(wt$signs),paste0('county_',levels(dd$county))))
      }
      robust_checks[[key]]<-bind_id(id,data.frame(n=50L,rank=ncol(X),residual_df=rdf,
        max_leverage=max(des$leverage),hc3_vs_sandwich_max_abs_error=error))
    }
  }
}
bind<-function(x){d<-do.call(rbind,x);rownames(d)<-NULL;d}
adjust_p <- function(d,columns,coefficient=FALSE) {
  
  
  
  term<-if(coefficient)d$term else d$test
  family<-ifelse(d$analysis=='landscape',
    paste(d$analysis,d$model,d$county_spec,term,sep='__'),
    paste(d$analysis,d$scenario,d$model,d$county_spec,term,sep='__'))
  for(cc in columns) {
    out<-paste0(cc,'_BH');d[[out]]<-NA_real_
    for(ix in split(seq_len(nrow(d)),family))d[[out]][ix]<-p.adjust(d[[cc]][ix],'BH')
  }
  d
}
co<-adjust_p(bind(coef_rows),'p_value',TRUE)
ct<-adjust_p(bind(cover_tests),'p_value')
st<-adjust_p(bind(structure_tests),'p_value')
hco<-adjust_p(bind(hc3_coefs),'p_value',TRUE)
hct<-adjust_p(bind(hc3_cover),c('p_HC3','p_wild_county_sign'))
hst<-adjust_p(bind(hc3_structure),c('p_HC3','p_wild_county_sign'))
write_table(co,'results','robustness_coefficients.csv')
write_table(ct,'results','robustness_joint_cover_tests.csv')
write_table(st,'results','robustness_structure_tests.csv')
write_table(hco,'results','robustness_hc3_coefficients.csv')
write_table(hct,'results','robustness_hc3_joint_cover_tests.csv')
write_table(hst,'results','robustness_hc3_structure_tests.csv')
write_table(bind(diagnostic_rows),'results/diagnostics','model_diagnostics.csv')
write_table(bind(vif_rows),'results/diagnostics','model_vif.csv')
write_table(bind(residual_rows),'results/diagnostics','model_residuals.csv')
write_table(bind(robust_checks),'results/diagnostics','model_hc3_verification.csv')
write_table(bind(wild_statistics),'results/diagnostics','model_wild_county_statistics.csv')
saveRDS(fits,file.path(root,'results','robustness_models.rds'))
saveRDS(model_data,file.path(root,'results','model_data_by_fit.rds'))
sha_after<-vapply(paths,function(p)digest(file=p,algo='sha256'),character(1))
stopifnot(identical(sha_before,sha_after))
write_table(data.frame(role=names(paths),path=unname(paths),sha256=unname(sha_before),
  unchanged_during_analysis=TRUE),'results/diagnostics','model_source_fingerprints.csv')
writeLines(c(
  'No AUC algorithm or recovery model is changed. No AUC null/randomization analysis is performed.',
  'The response is each plot mean random-removal AUC across the original parameter grid, analyzed separately for fixed rewiring and fixed extinction. Simulation repetitions are not independent plot replicates.',
  'Each model uses the same 50 restored plots, with equal plot weight. Reference plots are preserved in joined data but not assigned artificial restoration ages.',
  'Age is log1p-transformed; taxonomic richness and recorded abundance are log-transformed. Predictors are standardized over 50 unique restored plots. AUC is standardized separately within each scenario.',
  'Both Gaussian maximum-likelihood random county-intercept models and county fixed-effect models are retained. County-fixed confidence intervals are computed using HC3 and approximate t critical values with residual degrees of freedom.',
  'All specifications are retained regardless of P values. Architecture predictors are fitted separately. Community and node-count alternatives distinguish taxonomic richness from trophic-group richness. Full_size is a collinearity sensitivity.',
  'Overall cover association is tested jointly with the age-by-cover term. The cover coefficient alone is conditional on centered log1p(age), not an overall landscape test.',
  'Restricted county-block wild-sign checks enumerate all 64 Rademacher patterns, using HC2-adjusted restricted residuals and HC3-studentized Wald statistics. Tail fractions have no Monte Carlo plus-one correction. Six counties limit inferential resolution; enumeration is not an exact randomization test.',
  'A tail fraction of zero means no exceedances among these 64 patterns; it must not be presented as a zero underlying P value or conclusive evidence. HC3 and county-sign sensitivity results are reported together without selecting the smaller value.',
  'BH families: landscape tests/coefficients across the two scenario endpoints within each specification; architecture tests/coefficients across three structural predictors within each scenario and specification. Models are not selected by significance.',
  'Covariate adjustment estimates conditional associations; it does not establish causal structural effects or the complete mechanism of restoration.',
  'HC3 reference: https://sandwich.r-forge.r-project.org/reference/vcovHC.html',
  'Wild-cluster reference: https://www.nber.org/papers/t0344'
),file.path(root,'results/diagnostics','model_methods.txt'))
capture.output(sessionInfo(),file=file.path(root,'results/diagnostics','model_session_info.txt'))
cat('Completed',length(fits),'models; each uses 50 restored plots.\n')
print(hst[,c('scenario','model','focal','F','p_HC3','p_HC3_BH','p_wild_county_sign')],row.names=FALSE)
