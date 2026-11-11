

suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(jsonlite)
})
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(if(length(args)) args[1] else ".", mustWork=TRUE)
latest <- dirname(root)
for (d in c("inputs","results","figures")) dir.create(file.path(root,d),showWarnings=FALSE)
source <- file.path(latest,"01_Primary_recovery/inputs/plot_metadata.csv")
validation_sources <- c(source,
  file.path(latest,"06_Continuous_cover/data/plot_inputs.csv"),
  file.path(latest,"07_Spatial_diagnostics/inputs/plot_coordinates_matched.csv"),
  file.path(latest,"04_Cover_thresholds/inputs/plot_membership.csv"))
protected <- tools::md5sum(validation_sources)
d <- read.csv(source,check.names=FALSE)
stopifnot(nrow(d)==50L,!anyDuplicated(d$plot_id),
          setequal(d$plot_id,paste0("AG-",1:50)),
          all(complete.cases(d[,c("plot_id","age","cover_percent","county")])))
for (p in validation_sources[-1]) {
  x <- read.csv(p,check.names=FALSE)
  stopifnot(nrow(x)==50L,!anyDuplicated(x$plot_id),setequal(x$plot_id,d$plot_id))
  x <- x[match(d$plot_id,x$plot_id),]
  for (v in c("age","cover_percent","county")) stopifnot(max(abs(x[[v]]-d[[v]]))<1e-10)
}
d$county <- factor(d$county)
d$landscape <- factor(d$landscape,levels=c("low","high"))
stopifnot(nlevels(d$county)==6L,sum(d$landscape=="high")==22L)


elev_file <- file.path(root,"inputs/elevation.csv")
elevation_available <- file.exists(elev_file)
if(elevation_available) {
  e <- read.csv(elev_file)
  stopifnot(all(c("plot_id","elevation_m") %in% names(e)),nrow(e)==50L,
            !anyDuplicated(e$plot_id),setequal(e$plot_id,d$plot_id))
  d$elevation_m <- e$elevation_m[match(d$plot_id,e$plot_id)]
  stopifnot(is.numeric(d$elevation_m),all(is.finite(d$elevation_m)))
}
write.csv(d,file.path(root,"inputs/analysis_plots.csv"),row.names=FALSE)
continuous <- c("age","cover_percent",if(elevation_available)"elevation_m")
corrows <- list()
for(pair in combn(continuous,2,simplify=FALSE)) {
  for(method in c("spearman","pearson")) {
    ct <- cor.test(d[[pair[1]]],d[[pair[2]]],method=method,exact=FALSE)
    corrows[[length(corrows)+1L]] <- data.frame(variable1=pair[1],variable2=pair[2],
      method=method,n=nrow(d),estimate=unname(ct$estimate),p=ct$p.value,
      lower=if(method=="pearson")ct$conf.int[1] else NA_real_,
      upper=if(method=="pearson")ct$conf.int[2] else NA_real_)
  }
}
write.csv(do.call(rbind,corrows),file.path(root,"results/correlations.csv"),row.names=FALSE)
write.csv(cor(d[,continuous],method="spearman"),file.path(root,"results/spearman_matrix.csv"))
pmat <- matrix(NA_real_,length(continuous),length(continuous),dimnames=list(continuous,continuous))
for(pair in combn(continuous,2,simplify=FALSE)) {
  pmat[pair[1],pair[2]] <- pmat[pair[2],pair[1]] <-
    cor.test(d[[pair[1]]],d[[pair[2]]],method="spearman",exact=FALSE)$p.value
}
write.csv(pmat,file.path(root,"results/spearman_p_matrix.csv"))

group_tests <- list()
for(v in continuous) {
  fm <- as.formula(paste(v,"~county"))
  kw <- kruskal.test(fm,data=d)
  wel <- oneway.test(fm,data=d,var.equal=FALSE)
  eq <- oneway.test(fm,data=d,var.equal=TRUE)
  for(item in list(list(name="Kruskal-Wallis",fit=kw),
                   list(name="Welch ANOVA",fit=wel),
                   list(name="Equal-variance ANOVA",fit=eq))) {
    t <- item$fit
    group_tests[[length(group_tests)+1L]] <- data.frame(response=v,method=item$name,
      statistic=unname(t$statistic),df1=unname(t$parameter[1]),
      df2=if(length(t$parameter)>1)unname(t$parameter[2]) else NA_real_,p=t$p.value)
  }
}
write.csv(do.call(rbind,group_tests),file.path(root,"results/county_tests.csv"),row.names=FALSE)
county_summary <- do.call(rbind,lapply(levels(d$county),function(k){
  z<-d[d$county==k,]
  out <- data.frame(county=k,n=nrow(z),n_high=sum(z$landscape=="high"),
    n_low=sum(z$landscape=="low"),age_min=min(z$age),age_max=max(z$age),
    age_mean=mean(z$age),age_sd=sd(z$age),age_median=median(z$age),
    cover_min=min(z$cover_percent),cover_max=max(z$cover_percent),
    cover_mean=mean(z$cover_percent))
  if(elevation_available) {
    out$elevation_min_m <- min(z$elevation_m)
    out$elevation_max_m <- max(z$elevation_m)
    out$elevation_mean_m <- mean(z$elevation_m)
  }
  out
}))
write.csv(county_summary,file.path(root,"results/county_age_cover_summary.csv"),row.names=FALSE)


rd <- d
for(v in continuous)rd[[v]]<-rank(rd[[v]],ties.method="average")
raw <- lm(age~cover_percent+county,data=d)
rankfit <- lm(age~cover_percent+county,data=rd)
coefrows <- function(fit,label){
  s<-coef(summary(fit));ci<-confint(fit)
  data.frame(model=label,term=rownames(s),estimate=s[,1],SE=s[,2],statistic=s[,3],
    df=df.residual(fit),p=s[,4],lower=ci[,1],upper=ci[,2],row.names=NULL)
}
coef_out <- rbind(coefrows(raw,"raw age adjusted for county"),
                 coefrows(rankfit,"rank age adjusted for county"))
if(elevation_available) {
  raw_full <- lm(age~cover_percent+elevation_m+county,data=d)
  rank_full <- lm(age~cover_percent+elevation_m+county,data=rd)
  coef_out <- rbind(coef_out,coefrows(raw_full,"raw age: cover + elevation + county"),
                   coefrows(rank_full,"rank age: cover + elevation + county"))
}
write.csv(coef_out,
          file.path(root,"results/county_adjusted_associations.csv"),row.names=FALSE)
part_t<-coef(summary(rankfit))["cover_percent","t value"]
partial_r<-part_t/sqrt(part_t^2+df.residual(rankfit))
write.csv(data.frame(method="partial rank correlation adjusted for county",
  n=50,estimate=partial_r,df=df.residual(rankfit),
  p=coef(summary(rankfit))["cover_percent","Pr(>|t|)"]),
  file.path(root,"results/partial_rank_age_cover.csv"),row.names=FALSE)
partial_row <- function(fit,term,response,adjustment) {
  ss <- coef(summary(fit))[term,];tt<-ss["t value"];df<-df.residual(fit)
  data.frame(response=response,predictor=term,adjustment=adjustment,n=nrow(d),
    estimate=unname(tt/sqrt(tt^2+df)),df=df,p=unname(ss["Pr(>|t|)"]))
}
partials <- partial_row(rankfit,"cover_percent","age","county")
if(elevation_available) {
  partials <- rbind(partials,
    partial_row(rank_full,"cover_percent","age","county + elevation"),
    partial_row(rank_full,"elevation_m","age","county + cover"),
    partial_row(lm(age~elevation_m+county,rd),"elevation_m","age","county"),
    partial_row(lm(cover_percent~elevation_m+county,rd),"elevation_m","cover_percent","county"))
}
write.csv(partials,file.path(root,"results/partial_rank_associations.csv"),row.names=FALSE)


influence<-do.call(rbind,lapply(levels(d$county),function(k){
  z<-droplevels(d[d$county!=k,])
  cc<-cor.test(z$age,z$cover_percent,method="spearman",exact=FALSE)
  ww<-oneway.test(age~county,z,var.equal=FALSE)
  data.frame(omitted_county=k,n=nrow(z),spearman_rho=unname(cc$estimate),
    spearman_p=cc$p.value,welch_age_county_p=ww$p.value)
}))
write.csv(influence,file.path(root,"results/leave_one_county_out_diagnostics.csv"),row.names=FALSE)

rho <- cor.test(d$age,d$cover_percent,method="spearman",exact=FALSE)
source(file.path(root,"code","plot_chronosequence.R"))
plot_chronosequence(root)

status<-list(n=50,counties=6,age_range=range(d$age),elevation_available=elevation_available,
  status=if(elevation_available)"measured-covariate tests complete" else "partial: plot-level elevation unavailable",
  spearman_age_cover=list(rho=unname(rho$estimate),p=rho$p.value),
  correlations=do.call(rbind,corrows),partial_rank_associations=partials,
  elevation_range_m=if(elevation_available)range(d$elevation_m) else NULL,
  county_tests=do.call(rbind,group_tests),
  design_summary="Restoration-age coverage is uneven across counties. County comparisons include Kruskal-Wallis, Welch ANOVA and equal-variance ANOVA.")
write_json(status,file.path(root,"results/analysis_status.json"),pretty=TRUE,auto_unbox=TRUE,digits=NA)
capture.output(sessionInfo(),file=file.path(root,"results/sessionInfo.txt"))
stopifnot(identical(tools::md5sum(validation_sources),protected))
cat(toJSON(status,pretty=TRUE,auto_unbox=TRUE),"\n")
