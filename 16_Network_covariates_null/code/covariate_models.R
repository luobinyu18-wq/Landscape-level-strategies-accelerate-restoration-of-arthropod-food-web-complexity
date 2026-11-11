#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(lmerTest); library(lme4); library(ggplot2); library(patchwork)
})
script_arg <- commandArgs(FALSE)[grepl('^--file=', commandArgs(FALSE))][1]
script <- gsub('~+~', ' ', sub('^--file=', '', script_arg), fixed=TRUE)
root <- normalizePath(file.path(dirname(script), '..'), mustWork=TRUE)
dir.create(file.path(root,'results'), recursive=TRUE, showWarnings=FALSE)
dir.create(file.path(root,'results/diagnostics'), recursive=TRUE, showWarnings=FALSE)
dir.create(file.path(root,'figures'), recursive=TRUE, showWarnings=FALSE)
cov <- read.csv(file.path(root,'inputs','plot_covariates.csv'), check.names=FALSE)
net <- read.csv(file.path(root,'results','network_metrics.csv'), check.names=FALSE)
stopifnot(!anyDuplicated(cov$plot_id), !anyDuplicated(net$plot_id),
          setequal(cov$plot_id,net$plot_id))
d <- merge(cov,net,by='plot_id',all=TRUE,sort=FALSE)
if ('SCC_proportion' %in% names(d)) d$SCC_fraction <- d$SCC_proportion
if ('undirected_modularity' %in% names(d)) d$modularity <- d$undirected_modularity
if ('total_consumer_biomass' %in% names(d)) d$total_biomass <- d$total_consumer_biomass
rest <- d[grepl('^AG-',d$plot_id),]
rest <- rest[order(as.integer(sub('AG-','',rest$plot_id))),]
stopifnot(nrow(rest)==50L, !anyNA(rest[c('county','age','cover_percent',
  'taxon_richness','abundance_total','consumer_nodes','connectance')]))
rest$county <- factor(rest$county)
stopifnot(nlevels(rest$county)==6L, all(rest$age>0),all(rest$taxon_richness>0),
  all(rest$abundance_total>0),all(rest$consumer_nodes>0))
z <- function(x) as.numeric(scale(x))
rest$age_z <- z(log1p(rest$age))
rest$cover_z <- z(rest$cover_percent)
rest$richness_z <- z(log(rest$taxon_richness))
rest$abundance_z <- z(log(rest$abundance_total))
rest$nodes_z <- z(rest$consumer_nodes)
rest$connectance_z <- z(rest$connectance)
rest$biomass_z <- z(log(rest$total_biomass))
rest$log_links <- log1p(rest$directed_links)
write.csv(rest,file.path(root,'results','restored_analysis_data.csv'),row.names=FALSE)
controls <- c('age_z','cover_z','richness_z','abundance_z','nodes_z','connectance_z','biomass_z')
write.csv(cor(rest[controls]),file.path(root,'results/diagnostics','covariate_correlations.csv'))
transform_table <- data.frame(variable=c('age','cover_percent','taxon_richness','abundance_total','consumer_nodes','connectance','total_biomass'),
  transformation=c('log1p','none','log','log','none','none','log'),
  center=sapply(list(log1p(rest$age),rest$cover_percent,log(rest$taxon_richness),log(rest$abundance_total),rest$consumer_nodes,rest$connectance,log(rest$total_biomass)),mean),
  scale=sapply(list(log1p(rest$age),rest$cover_percent,log(rest$taxon_richness),log(rest$abundance_total),rest$consumer_nodes,rest$connectance,log(rest$total_biomass)),sd))
write.csv(transform_table,file.path(root,'results','predictor_scaling.csv'),row.names=FALSE)




model_specs <- function(response) {
  out <- list(Baseline='age_z * cover_z',
    Community='age_z * cover_z + richness_z + abundance_z',
    Network_abundance='age_z * cover_z + nodes_z + abundance_z',
    Community_nodes='age_z * cover_z + richness_z + abundance_z + nodes_z')
  if(response=='consumer_nodes') {
    out$Community_nodes <- NULL; out$Network_abundance <- NULL
  }
  
  if(!response %in% c('connectance','consumer_nodes','log_links')) {
    out$Community_connectance <- paste(out$Community,'+ connectance_z')
    out$Network_abundance_connectance <- paste(out$Network_abundance,'+ connectance_z')
    out$Community_nodes_connectance <- paste(out$Community_nodes,'+ connectance_z')
  }
  out
}
coef_rows <- list(); diagnostics <- list(); vif_rows <- list(); residual_rows <- list()
test_rows <- list(); fits <- list(); counter <- 0L
fit_one <- function(data,response,model_name,rhs,analysis='observed',county_fixed=FALSE) {
  dd <- data[complete.cases(data[c(response,controls)]),]
  if(nrow(dd)<15 || sd(dd[[response]]) < 1e-10) return(NULL)
  dd$y <- z(dd[[response]])
  form <- as.formula(paste('y ~',rhs,if(county_fixed) '+ county' else '+ (1 | county)'))
  warn <- character()
  fit <- withCallingHandlers(if(county_fixed) lm(form,data=dd) else
    lmerTest::lmer(form,data=dd,REML=FALSE,
      control=lmerControl(optimizer='bobyqa',optCtrl=list(maxfun=2e5))),
    warning=function(w){warn <<- c(warn,conditionMessage(w));invokeRestart('muffleWarning')})
  sm <- coef(summary(fit)); terms <- rownames(sm)
  df <- if(county_fixed) rep(df.residual(fit),nrow(sm)) else sm[,'df']
  crit <- qt(.975,df)
  co <- data.frame(analysis,response,model=model_name,county_spec=if(county_fixed)'fixed' else 'random',
    term=terms,estimate=sm[,1],std_error=sm[,2],df=df,
    conf_low=sm[,1]-crit*sm[,2],conf_high=sm[,1]+crit*sm[,2],
    statistic=sm[,ncol(sm)-1],p_value=sm[,ncol(sm)],n=nrow(dd),row.names=NULL)
  x <- if(county_fixed) model.matrix(fit) else getME(fit,'X')
  x <- x[,!grepl('Intercept',colnames(x)),drop=FALSE]
  report_columns <- which(!grepl('^county',colnames(x)))
  vi <- sapply(report_columns,function(j) {
    if(ncol(x)==1) return(1)
    rr <- summary(lm(x[,j]~x[,-j,drop=FALSE]))$r.squared
    if(!is.finite(rr)||rr>=1-1e-12) Inf else 1/(1-rr)
  })
  vf <- data.frame(analysis,response,model=model_name,county_spec=if(county_fixed)'fixed' else 'random',term=colnames(x)[report_columns],VIF=vi)
  re <- residuals(fit); fv <- fitted(fit)
  qq_p <- if(length(unique(re))>2) shapiro.test(re)$p.value else NA_real_
  hp <- suppressWarnings(cor.test(abs(re),fv,method='spearman',exact=FALSE)$p.value)
  dg <- data.frame(analysis,response,model=model_name,county_spec=if(county_fixed)'fixed' else 'random',n=nrow(dd),
    counties=nlevels(droplevels(dd$county)),singular=if(county_fixed)NA else isSingular(fit),
    county_sd=if(county_fixed)NA else attr(VarCorr(fit)$county,'stddev')[1],
    sigma=sigma(fit),AIC=AIC(fit),max_VIF=max(vi),
    residual_shapiro_p=qq_p,absolute_residual_fitted_spearman_p=hp,
    warning=paste(unique(warn),collapse='; '),
    convergence=if(county_fixed)'' else paste(fit@optinfo$conv$lme4$messages,collapse='; '))
  res <- data.frame(analysis,response,model=model_name,county_spec=if(county_fixed)'fixed' else 'random',
    plot_id=dd$plot_id,observed=dd$y,fitted=fv,residual=re)
  list(fit=fit,coef=co,diagnostic=dg,vif=vf,residual=res)
}
store_fit <- function(obj,key) {
  if(is.null(obj)) return(invisible(NULL))
  counter <<- counter+1L
  coef_rows[[counter]] <<- obj$coef; diagnostics[[counter]] <<- obj$diagnostic
  vif_rows[[counter]] <<- obj$vif; residual_rows[[counter]] <<- obj$residual
  fits[[key]] <<- obj$fit
}
responses <- c('consumer_nodes','log_links','connectance','SCC_fraction','modularity','NODF')
for(response in responses) {
  specs <- model_specs(response)
  for(nm in names(specs)) for(fixed in c(FALSE,TRUE)) {
    key <- paste('observed',response,nm,if(fixed)'fixed' else 'random',sep='__')
    obj <- fit_one(rest,response,nm,specs[[nm]],county_fixed=fixed)
    store_fit(obj,key)
  }
}



all_co <- do.call(rbind,coef_rows); all_dg <- do.call(rbind,diagnostics)
all_vf <- do.call(rbind,vif_rows); all_re <- do.call(rbind,residual_rows)


joint <- list(); conditional_slopes <- list()
for(key in names(fits)) {
  fit <- fits[[key]]
  spec <- strsplit(key,'__',fixed=TRUE)[[1]]
  be <- if(inherits(fit,'merMod')) fixef(fit) else coef(fit)
  vv <- as.matrix(vcov(fit))
  if(!all(c('cover_z','age_z:cover_z') %in% names(be))) next
  L <- matrix(0,2,length(be),dimnames=list(NULL,names(be)))
  L[1,'cover_z']<-1;L[2,'age_z:cover_z']<-1
  if(inherits(fit,'lmerModLmerTest')) {
    jt <- lmerTest::contestMD(fit,L,ddf='Satterthwaite')
    df1<-jt$NumDF;df2<-jt$DenDF;Fstat<-jt[['F value']];pv<-jt[['Pr(>F)']]
  } else {
    q<-drop(L%*%be);df1<-2;df2<-df.residual(fit)
    Fstat<-drop(t(q)%*%solve(L%*%vv%*%t(L),q))/df1
    pv<-pf(Fstat,df1,df2,lower.tail=FALSE)
  }
  joint[[length(joint)+1]]<-data.frame(analysis=spec[1],response=spec[2],model=spec[3],
    county_spec=spec[4],test='cover plus age-by-cover',F=Fstat,df1=df1,df2=df2,p_value=pv)
  for(a in c(1,5,10,20,30)) {
    az<-(log1p(a)-mean(log1p(rest$age)))/sd(log1p(rest$age))
    K<-setNames(rep(0,length(be)),names(be));K['cover_z']<-1;K['age_z:cover_z']<-az
    if(inherits(fit,'lmerModLmerTest')) {
      ct<-lmerTest::contest1D(fit,K,ddf='Satterthwaite')
      est<-ct$Estimate;se<-ct[['Std. Error']];ddf<-ct$df
    } else {est<-sum(K*be);se<-sqrt(drop(t(K)%*%vv%*%K));ddf<-df.residual(fit)}
    conditional_slopes[[length(conditional_slopes)+1]]<-data.frame(analysis=spec[1],response=spec[2],
      model=spec[3],county_spec=spec[4],age=a,estimate=est,conf_low=est-qt(.975,ddf)*se,
      conf_high=est+qt(.975,ddf)*se,df=ddf)
  }
}
jt<-do.call(rbind,joint);jt$p_BH<-NA_real_
for(ii in split(seq_len(nrow(jt)),interaction(jt$analysis,jt$model,jt$county_spec,drop=TRUE)))
  jt$p_BH[ii]<-p.adjust(jt$p_value[ii],'BH')
write.csv(jt,file.path(root,'results','covariate_joint_cover_tests.csv'),row.names=FALSE)
write.csv(do.call(rbind,conditional_slopes),file.path(root,'results','conditional_cover_slopes.csv'),row.names=FALSE)

all_co$p_BH <- NA_real_
families <- interaction(all_co$analysis,all_co$model,all_co$county_spec,all_co$term,drop=TRUE)
for(ii in split(seq_len(nrow(all_co)),families)) all_co$p_BH[ii] <- p.adjust(all_co$p_value[ii],'BH')
write.csv(all_co,file.path(root,'results','covariate_coefficients.csv'),row.names=FALSE)
write.csv(all_dg,file.path(root,'results/diagnostics','covariate_model_diagnostics.csv'),row.names=FALSE)
write.csv(all_vf,file.path(root,'results/diagnostics','covariate_model_vif.csv'),row.names=FALSE)
write.csv(all_re,file.path(root,'results/diagnostics','covariate_model_residuals.csv'),row.names=FALSE)
saveRDS(fits,file.path(root,'results','covariate_models.rds'))

labels <- c(consumer_nodes='Trophic-group richness',log_links='Interaction count',
  connectance='Connectance',SCC_fraction='SCC proportion',modularity='Modularity',NODF='Nestedness',AUC='Robustness (AUC)')
model_levels <- c('Baseline','Community','Community_connectance')
pdat <- subset(all_co,county_spec=='random' & term %in% c('cover_z','age_z','age_z:cover_z') & model %in% model_levels)
pdat$model <- factor(pdat$model,levels=model_levels)
pdat$response_label <- factor(labels[pdat$response],levels=rev(labels[responses]))
pdat$term <- factor(pdat$term,levels=c('cover_z','age_z','age_z:cover_z'),
  labels=c('Habitat cover','Restoration age','Age × cover'))
p <- ggplot(pdat,aes(x=estimate,y=response_label,shape=model,colour=model))+
  geom_vline(xintercept=0,linetype='dashed',colour='grey65',linewidth=.35)+
  geom_errorbar(aes(xmin=conf_low,xmax=conf_high),orientation='y',width=.1,
    position=position_dodge(width=.62),linewidth=.4)+
  geom_point(position=position_dodge(width=.62),size=1.8)+
  facet_wrap(~term,nrow=1,scales='free_x')+
  scale_colour_manual(values=c('#1A1A1A','#999999','#444444'))+
  scale_shape_manual(values=c(16,1,17))+
  labs(x='Standardized coefficient (95% confidence interval)',y=NULL,shape=NULL,colour=NULL)+
  theme_classic(base_size=10)+theme(legend.position='bottom',strip.background=element_blank(),
    axis.text=element_text(colour='black'),legend.text=element_text(size=8))
for(ext in c('png','pdf')) ggsave(file.path(root,'figures',paste0('Covariate_adjusted_effects.',ext)),p,width=11,height=5,dpi=320)
capture.output(sessionInfo(),file=file.path(root,'results/diagnostics','covariate_session_info.txt'))
cat('Completed',length(fits),'models on',nrow(rest),'restored plots.\n')
print(subset(all_dg,county_spec=='random',select=c(response,model,singular,max_VIF)))
