#!/usr/bin/env Rscript

suppressPackageStartupMessages({library(lme4);library(lmerTest);library(ggplot2);library(patchwork)})
sarg<-commandArgs(FALSE)[grepl('^--file=',commandArgs(FALSE))][1]
script<-gsub('~+~',' ',sub('^--file=','',sarg),fixed=TRUE)
root<-normalizePath(file.path(dirname(script),'..'))
dat<-read.csv(file.path(root,'results','restored_analysis_data.csv'))
dat$county<-factor(dat$county)
ss<-read.csv(file.path(root,'results','null_formal_summary.csv'))
cv<-read.csv(file.path(root,'inputs','plot_covariates.csv'))
stopifnot(all(ss$phase=='formal'),all(ss$draws>=999),!anyDuplicated(paste(ss$plot_id,ss$metric)))
metrics<-c('SCC_proportion','undirected_modularity','NODF')
labels<-c(SCC_proportion='SCC proportion',undirected_modularity='Modularity',NODF='Nestedness')
out<-list();dg<-list();joint<-list();fits<-list();resids<-list();scaling<-list()
specs<-list(Baseline='age_z * cover_z',Community='age_z * cover_z + richness_z + abundance_z')
for(metric in metrics) for(endpoint in c('SES','deviation')) {
  z<-ss[ss$metric==metric,];stopifnot(nrow(z)==70)
  z$deviation<-z$observed-z$null_mean
  d<-merge(dat,z[,c('plot_id',endpoint,'variable')],by='plot_id',all.x=TRUE,sort=FALSE)
  valid<-is.finite(d[[endpoint]])
  d<-d[valid,]; d$y<-as.numeric(scale(d[[endpoint]]))
  scaling[[length(scaling)+1]]<-data.frame(metric,endpoint,n=nrow(d),
    center=mean(d[[endpoint]]),scale=sd(d[[endpoint]]),
    omitted_plots=paste(dat$plot_id[!dat$plot_id %in% d$plot_id],collapse=';'))
  for(nm in names(specs)) for(cs in c('random','fixed')) {
    formula<-as.formula(paste('y ~',specs[[nm]],if(cs=='random')'+ (1|county)' else '+ county'))
    fit<-if(cs=='random')lmerTest::lmer(formula,d,REML=FALSE,
      control=lmerControl(optimizer='bobyqa',optCtrl=list(maxfun=2e5))) else lm(formula,d)
    key<-paste(metric,endpoint,nm,cs,sep='__');fits[[key]]<-fit
    sm<-coef(summary(fit));df<-if(cs=='random')sm[,'df']else rep(df.residual(fit),nrow(sm))
    out[[length(out)+1]]<-data.frame(metric,endpoint,model=nm,county_spec=cs,
      term=rownames(sm),estimate=sm[,1],std_error=sm[,2],df,
      conf_low=sm[,1]-qt(.975,df)*sm[,2],conf_high=sm[,1]+qt(.975,df)*sm[,2],
      p_value=sm[,ncol(sm)],n=nrow(d),row.names=NULL)
    re<-residuals(fit);fv<-fitted(fit)
    dg[[length(dg)+1]]<-data.frame(metric,endpoint,model=nm,county_spec=cs,n=nrow(d),
      singular=if(cs=='random')isSingular(fit)else NA,
      shapiro_p=shapiro.test(re)$p.value,
      heteroscedasticity_p=suppressWarnings(cor.test(abs(re),fv,method='spearman',exact=FALSE)$p.value),
      convergence=if(cs=='fixed')'' else paste(fit@optinfo$conv$lme4$messages,collapse=';'))
    resids[[length(resids)+1]]<-data.frame(metric,endpoint,model=nm,county_spec=cs,
      plot_id=d$plot_id,fitted=fv,residual=re)
    be<-if(cs=='random')fixef(fit)else coef(fit)
    V<-as.matrix(vcov(fit));L<-matrix(0,2,length(be),dimnames=list(NULL,names(be)))
    L[1,'cover_z']<-1;L[2,'age_z:cover_z']<-1
    if(cs=='random') {
      jt<-lmerTest::contestMD(fit,L,ddf='Satterthwaite')
      Fv<-jt[['F value']];df1<-jt$NumDF;df2<-jt$DenDF;pv<-jt[['Pr(>F)']]
    } else {
      q<-drop(L%*%be);df1<-2;df2<-df.residual(fit)
      Fv<-drop(t(q)%*%solve(L%*%V%*%t(L),q))/2
      pv<-pf(Fv,df1,df2,lower.tail=FALSE)
    }
    joint[[length(joint)+1]]<-data.frame(metric,endpoint,model=nm,county_spec=cs,n=nrow(d),F=Fv,df1,df2,p_value=pv)
  }
}
co<-do.call(rbind,out);jt<-do.call(rbind,joint)
co$p_BH<-NA_real_;jt$p_BH<-NA_real_
for(ii in split(seq_len(nrow(co)),interaction(co$endpoint,co$model,co$county_spec,co$term,drop=TRUE)))
  co$p_BH[ii]<-p.adjust(co$p_value[ii],'BH')
for(ii in split(seq_len(nrow(jt)),interaction(jt$endpoint,jt$model,jt$county_spec,drop=TRUE)))
  jt$p_BH[ii]<-p.adjust(jt$p_value[ii],'BH')
write.csv(co,file.path(root,'results','null_effect_coefficients.csv'),row.names=FALSE)
write.csv(jt,file.path(root,'results','null_joint_cover_tests.csv'),row.names=FALSE)
write.csv(do.call(rbind,scaling),file.path(root,'results','null_endpoint_scaling.csv'),row.names=FALSE)
write.csv(do.call(rbind,dg),file.path(root,'results/diagnostics','null_effect_model_diagnostics.csv'),row.names=FALSE)
write.csv(do.call(rbind,resids),file.path(root,'results/diagnostics','null_effect_model_residuals.csv'),row.names=FALSE)
saveRDS(fits,file.path(root,'results','null_effect_models.rds'))


plotdat<-merge(ss[ss$metric %in% metrics,],cv[,c('plot_id','state','landscape')],by='plot_id')
plotdat$group<-ifelse(plotdat$state=='restored',ifelse(plotdat$landscape=='high','High-cover restored','Low-cover restored'),
  ifelse(plotdat$state=='intact','Intact','Degraded'))
plotdat$group<-factor(plotdat$group,levels=c('Intact','High-cover restored','Low-cover restored','Degraded'))
plotdat$metric_label<-factor(labels[plotdat$metric],levels=labels[metrics])
p<-ggplot(plotdat,aes(null_mean,observed,shape=group,colour=group))+
  geom_abline(intercept=0,slope=1,linetype='dashed',colour='grey65',linewidth=.4)+
  geom_point(size=1.8,alpha=.8)+facet_wrap(~metric_label,scales='free',nrow=1)+
  scale_colour_manual(values=c('black','#555555','#999999','#BBBBBB'))+
  scale_shape_manual(values=c(16,17,1,2))+
  labs(x='Mean of constrained null networks',y='Reconstructed network',colour=NULL,shape=NULL)+
  theme_classic(base_size=10)+theme(legend.position='bottom',strip.background=element_blank(),axis.text=element_text(colour='black'))
for(ext in c('png','pdf'))ggsave(file.path(root,'figures',paste0('Observed_vs_null_structure.',ext)),p,width=10,height=3.8,dpi=320)
pd<-subset(co,endpoint=='SES' & county_spec=='random' & term %in% c('age_z','cover_z','age_z:cover_z'))
pd$metric_label<-factor(labels[pd$metric],levels=rev(labels[metrics]))
pd$term<-factor(pd$term,levels=c('cover_z','age_z','age_z:cover_z'),labels=c('Habitat cover','Restoration age','Age × cover'))
pd$model<-factor(pd$model,levels=c('Baseline','Community'))
p2<-ggplot(pd,aes(estimate,metric_label,shape=model,colour=model))+
  geom_vline(xintercept=0,linetype='dashed',colour='grey65',linewidth=.35)+
  geom_errorbar(aes(xmin=conf_low,xmax=conf_high),orientation='y',width=.1,
    position=position_dodge(.45),linewidth=.45)+
  geom_point(position=position_dodge(.45),size=2)+
  facet_wrap(~term,nrow=1,scales='free_x')+
  scale_shape_manual(values=c(16,1))+scale_colour_manual(values=c('black','#777777'))+
  labs(x='Standardized coefficient for null-model SES (95% confidence interval)',y=NULL,colour=NULL,shape=NULL)+
  theme_classic(base_size=10)+theme(legend.position='bottom',strip.background=element_blank(),axis.text=element_text(colour='black'))
for(ext in c('png','pdf'))ggsave(file.path(root,'figures',paste0('Null_model_adjusted_effects.',ext)),p2,width=10,height=3.9,dpi=320)
capture.output(sessionInfo(),file=file.path(root,'results/diagnostics','null_effect_session_info.txt'))
print(subset(jt,county_spec=='random'))
