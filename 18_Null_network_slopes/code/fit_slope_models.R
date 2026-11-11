#!/usr/bin/env Rscript




suppressPackageStartupMessages({library(matrixStats);library(digest);library(jsonlite)})
argv<-commandArgs(trailingOnly=TRUE)
arg<-function(name,default) {
  hit<-argv[startsWith(argv,paste0('--',name,'='))]
  if(length(hit)>1)stop('Duplicate argument: ',name)
  if(length(hit))sub(paste0('^--',name,'='),'',hit)else default
}
allowed<-grepl('^--(metrics|grid|fine-grid|draws|seed|auc-input)=',argv)|argv%in%c('--benchmark','--stan-check','--auc-precision')
if(any(!allowed))stop('Unknown arguments: ',paste(argv[!allowed],collapse=', '))
grid_n<-as.integer(arg('grid','96'));fine_n<-as.integer(arg('fine-grid','144'))
ndraw<-as.integer(arg('draws','2000'));master_seed<-as.integer(arg('seed','20260924'))
stopifnot(grid_n>=32L,fine_n>grid_n,ndraw>=500L)
benchmark<-'--benchmark'%in%argv;stan_check<-'--stan-check'%in%argv
auc_precision<-'--auc-precision'%in%argv
if(auc_precision && (benchmark||stan_check))stop('Precision mode cannot be combined with benchmark or Stan checks')
sarg<-commandArgs(FALSE)[grepl('^--file=',commandArgs(FALSE))][1]
script<-gsub('~+~',' ',sub('^--file=','',sarg),fixed=TRUE)
root<-normalizePath(file.path(dirname(script),'..'),mustWork=TRUE)
outdir<-file.path(root,'results','posterior')
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
dir.create(file.path(root,'results/diagnostics'),recursive=TRUE,showWarnings=FALSE)
paths<-file.path(root,'inputs',c('observed_metrics.csv','null_metrics.csv','plot_covariates.csv'))
names(paths)<-c('observed','null','covariates')
hashes<-vapply(paths,function(p)digest(file=p,algo='sha256'),character(1))
obs<-read.csv(paths['observed'],check.names=FALSE)
nul<-read.csv(paths['null'],check.names=FALSE)
cov<-read.csv(paths['covariates'],check.names=FALSE)
ids<-paste0('AG-',1:50)
stopifnot(!anyDuplicated(obs$plot_id),!anyDuplicated(cov$plot_id),
  all(ids%in%obs$plot_id),all(ids%in%cov$plot_id),
  !anyDuplicated(paste(nul$plot_id,nul$iteration)),setequal(nul$iteration,1:999))
obs<-obs[match(ids,obs$plot_id),];cov<-cov[match(ids,cov$plot_id),]
nul<-nul[nul$plot_id%in%ids,]
stopifnot(nrow(nul)==49950L,all(table(nul$iteration)==50L))
known_metrics<-c('modularity','NODF','SCC_fraction','AUC_fixed_rewiring','AUC_fixed_extinction',
  'auc_fixed_rewiring','auc_fixed_extinction')
available<-intersect(known_metrics,intersect(names(obs),names(nul)))
metric_arg<-arg('metrics',paste(available,collapse=','))
metrics<-strsplit(metric_arg,',',fixed=TRUE)[[1]]
if(auc_precision)metrics<-metrics[grepl('^(AUC|auc)_',metrics)]
stopifnot(length(metrics)>0,all(metrics%in%available))
z<-function(v)as.numeric(scale(v))
design_data<-data.frame(plot_id=ids,county=factor(cov$county),
  age_z=z(log1p(cov$age)),cover_z=z(cov$cover_percent))
X<-model.matrix(~age_z*cover_z,design_data)
Z<-model.matrix(~0+county,design_data)
stopifnot(nrow(X)==50L,ncol(X)==4L,ncol(Z)==6L,all(is.finite(X)))
beta_sd<-2.5
Dqr<-qr(cbind(X,Z));r<-Dqr$rank
Q<-qr.Q(Dqr)[,seq_len(r),drop=FALSE]
Xq<-crossprod(Q,X);Zq<-crossprod(Q,Z)
stopifnot(max(abs(crossprod(Q)-diag(r)))<1e-12,
  max(abs(X-Q%*%Xq))<1e-10,max(abs(Z-Q%*%Zq))<1e-10)
term_names<-colnames(X)

gauss_legendre<-function(n,a,b) {
  k<-seq_len(n-1L);v<-k/sqrt(4*k*k-1)
  J<-matrix(0,n,n);J[cbind(k,k+1)]<-v;J[cbind(k+1,k)]<-v
  eg<-eigen(J,symmetric=TRUE);ord<-order(eg$values)
  list(nodes=(a+b)/2+(b-a)/2*eg$values[ord],weights=(b-a)*eg$vectors[1,ord]^2)
}
build_grid<-function(n) {
  
  
  sg<-gauss_legendre(n,-8,2);tg<-gauss_legendre(n,0,sqrt(6))
  sigma<-exp(sg$nodes);tau<-tg$nodes^2
  G<-n*n;K<-ncol(X)
  mapping<-array(0,c(K,r,G));chol_beta<-array(0,c(K,K,G))
  variance_beta<-matrix(0,G,K);log_base<-numeric(G)
  eigenvectors<-array(0,c(r,r,n));inverse_eigenvalues<-vector('list',n)
  grid_sigma<-rep(sigma,n);grid_tau<-rep(tau,each=n)
  clipping<-0L
  for(t in seq_len(n)) {
    et<-eigen(beta_sd^2*tcrossprod(Xq)+tau[t]^2*tcrossprod(Zq),symmetric=TRUE)
    stopifnot(min(et$values)>-1e-8)
    ev<-pmax(et$values,0);eigenvectors[,,t]<-et$vectors
    inv<-1/outer(sigma^2,ev,'+');inverse_eigenvalues[[t]]<-inv
    B<-beta_sd^2*t(Xq)%*%et$vectors
    for(s in seq_len(n)) {
      g<-(t-1L)*n+s
      mapping[,,g]<-sweep(B,2,inv[s,],'*')%*%t(et$vectors)
      C<-diag(beta_sd^2,K)-sweep(B,2,inv[s,],'*')%*%t(B)
      C<-(C+t(C))/2
      ce<-eigen(C,symmetric=TRUE)
      if(min(ce$values)<=1e-12) {
        clipping<-clipping+1L
        C<-ce$vectors%*%diag(pmax(ce$values,1e-12),K)%*%t(ce$vectors)
      }
      chol_beta[,,g]<-t(chol(C));variance_beta[g,]<-diag(C)
      log_base[g]<-log(sg$weights[s])+log(sigma[s])+log(tg$weights[t])+log(2*tg$nodes[t])+
        dnorm(sigma[s],0,1,log=TRUE)+dnorm(tau[t],0,1,log=TRUE)+2*log(2)-
        .5*(sum(log(sigma[s]^2+ev))+(nrow(X)-r)*log(sigma[s]^2)+nrow(X)*log(2*pi))
    }
  }
  list(n=n,sigma=grid_sigma,tau=grid_tau,unique_sigma=sigma,
    mapping=mapping,chol=chol_beta,variance=variance_beta,log_base=log_base,
    eigenvectors=eigenvectors,inverse=inverse_eigenvalues,clipped_states=clipping)
}
posterior_weights<-function(grid,Y) {
  U<-crossprod(Q,Y);res_ss<-colSums(Y^2)-colSums(U^2)
  stopifnot(all(res_ss>1e-10))
  lw<-matrix(0,grid$n^2,ncol(Y))
  for(t in seq_len(grid$n)) {
    iy<-seq.int((t-1L)*grid$n+1L,t*grid$n)
    ur<-crossprod(grid$eigenvectors[,,t],U)
    quad<-grid$inverse[[t]]%*%(ur^2)+outer(1/grid$unique_sigma^2,res_ss)
    lw[iy,]<-grid$log_base[iy]-.5*quad
  }
  normalizer<-matrixStats::colLogSumExps(lw)
  w<-exp(sweep(lw,2,normalizer,'-'))
  stopifnot(all(abs(colSums(w)-1)<1e-10))
  list(weights=w,U=U,log_evidence=normalizer,residual_ss=res_ss)
}
mixture_summary<-function(grid,w,u,draws=0L,seed=1L) {
  ord<-order(w,decreasing=TRUE)
  keep_n<-which(cumsum(w[ord])>=1-1e-10)[1]
  if(is.na(keep_n))keep_n<-length(w)
  active<-ord[seq_len(keep_n)];discarded<-1-sum(w[active]);wa<-w[active]/sum(w[active])
  means<-vapply(seq_len(ncol(X)),function(k)
    drop(t(grid$mapping[k,,active,drop=FALSE][1,,,drop=TRUE])%*%u),numeric(length(active)))
  
  means<-matrix(means,nrow=length(active),ncol=ncol(X))
  vv<-grid$variance[active,,drop=FALSE]
  mm<-colSums(means*wa);sd<-sqrt(pmax(0,colSums((vv+means^2)*wa)-mm^2))
  quant<-vapply(seq_len(ncol(X)),function(k) {
    ss<-sqrt(vv[,k]);lo<-min(means[,k]-9*ss);hi<-max(means[,k]+9*ss)
    vapply(c(.025,.5,.975),function(p)
      uniroot(function(x)sum(wa*pnorm((x-means[,k])/ss))-p,c(lo,hi),tol=1e-8)$root,numeric(1))
  },numeric(3))
  summary<-data.frame(term=term_names,mean=mm,sd=sd,q025=quant[1,],median=quant[2,],q975=quant[3,],
    probability_positive=vapply(seq_len(ncol(X)),function(k)sum(wa*pnorm(means[,k]/sqrt(vv[,k]))),numeric(1)))
  samples<-NULL;latent_sd<-NULL
  if(draws>0L) {
    set.seed(seed)
    choice<-sample.int(length(active),draws,replace=TRUE,prob=wa)
    selected<-active[choice];noise<-matrix(rnorm(draws*ncol(X)),draws,ncol(X))
    samples<-means[choice,,drop=FALSE]
    for(k in seq_len(ncol(X)))for(j in seq_len(k))
      samples[,k]<-samples[,k]+grid$chol[k,j,selected]*noise[,j]
    colnames(samples)<-term_names
    latent_sd<-data.frame(sigma=grid$sigma[selected],tau=grid$tau[selected])
  }
  list(summary=summary,draws=samples,latent_sd=latent_sd,
    discarded_mass=discarded,active_nodes=length(active))
}
observed_ppc<-function(fit,y,center,scale,seed) {
  
  
  set.seed(seed)
  B<-nrow(fit$draws);J<-ncol(Z)
  mu<-fit$draws%*%t(X)
  residual<-matrix(y,B,length(y),byrow=TRUE)-mu
  sig2<-fit$latent_sd$sigma^2;ta2<-fit$latent_sd$tau^2
  den<-outer(sig2,rep(1,J))+outer(ta2,colSums(Z))
  county_mean<-(residual%*%Z)*ta2/den
  county_sd<-sqrt(outer(sig2*ta2,rep(1,J))/den)
  county_draw<-county_mean+county_sd*matrix(rnorm(B*J),B,J)
  latent<-mu+county_draw%*%t(Z)
  predictive<-latent+matrix(rnorm(B*nrow(X)),B,nrow(X))*fit$latent_sd$sigma
  qq<-apply(predictive,2,quantile,probs=c(.025,.5,.975))
  ff<-colMeans(latent)
  data.frame(plot_id=ids,observed_standardized=y,observed_raw=y*scale+center,
    fitted_standardized=ff,fitted_raw=ff*scale+center,residual_standardized=y-ff,
    predictive_q025_standardized=qq[1,],predictive_median_standardized=qq[2,],
    predictive_q975_standardized=qq[3,],predictive_q025_raw=qq[1,]*scale+center,
    predictive_median_raw=qq[2,]*scale+center,predictive_q975_raw=qq[3,]*scale+center,
    predictive_quantile=colMeans(predictive<=matrix(y,B,length(y),byrow=TRUE)))
}
boundary_summary<-function(grid,post) {
  w<-post$weights
  data.frame(model_index=seq_len(ncol(w))-1L,
    sigma_low_band_mass=colSums(w[grid$sigma<.001,,drop=FALSE]),
    sigma_upper_band_mass=colSums(w[grid$sigma>5,,drop=FALSE]),
    tau_upper_band_mass=colSums(w[grid$tau>5,,drop=FALSE]),
    sigma_mean=colSums(w*grid$sigma),tau_mean=colSums(w*grid$tau),
    effective_grid_nodes=1/colSums(w^2),log_evidence=post$log_evidence,
    residual_ss=post$residual_ss)
}
metric_data<-function(metric) {
  yobs<-obs[[metric]];stopifnot(all(is.finite(yobs)),sd(yobs)>0)
  center<-mean(yobs);scale<-sd(yobs)
  order_key<-paste(rep(ids,999),rep(1:999,each=50))
  ni<-match(order_key,paste(nul$plot_id,nul$iteration))
  stopifnot(!anyNA(ni))
  ynull<-matrix(nul[[metric]][ni],nrow=50,ncol=999)
  stopifnot(all(is.finite(ynull)))
  list(Y=(cbind(observed=yobs,ynull)-center)/scale,center=center,scale=scale)
}
if(!auc_precision)write_json(list(formula='standardized_y ~ z(log1p(age)) * z(cover_percent) + (1 | county)',
  n=50,counties=6,fixed_terms=term_names,rank=r,
  priors=list(beta='Normal(0,2.5)',sigma='half Normal(0,1)',tau='half Normal(0,1)'),
  response_scaling='Mean and SD of the 50 observed AG plots for this metric; identical scaling for all null datasets',
  integration='Gaussian effects integrated analytically; Gauss-Legendre over log(sigma) and sqrt(tau)',
  interval_meaning='Within-model posterior credible intervals; null datasets are separate models, not pooled observations',
  sigma_bounds=c(exp(-8),exp(2)),tau_bounds=c(0,6),grid_nodes=grid_n,fine_grid_nodes=fine_n),
  file.path(root,'results/diagnostics','bayes_design.json'),pretty=TRUE,auto_unbox=TRUE)
started<-proc.time()[['elapsed']]
grid<-build_grid(grid_n)
cat('Prepared',grid_n^2,'conditional Gaussian states in',proc.time()[['elapsed']]-started,'seconds.\n')
if(auc_precision) {
  input_path<-arg('auc-input',file.path(root,'results','auc','plot_null_auc.csv'))
  half_input<-read.csv(input_path,check.names=FALSE)
  half_hash<-digest(file=input_path,algo='sha256')
  needed<-c('plot_id','draw_id','scenario','auc','first_half_mean','second_half_mean','nsim')
  stopifnot(all(needed%in%names(half_input)),nrow(half_input)==100000L,
    !anyDuplicated(paste(half_input$plot_id,half_input$draw_id,half_input$scenario)),
    setequal(half_input$draw_id,0:999),all(half_input$nsim==1000L),
    all(abs(half_input$auc-(half_input$first_half_mean+half_input$second_half_mean)/2)<1e-10))
  fine<-build_grid(fine_n)
  selected_models<-c(0L,1L,250L,500L,750L,999L)
  precision_summaries<-precision_convergence<-precision_boundaries<-precision_timing<-list()
  half_labels<-c(first500='first_half_mean',last500='second_half_mean')
  for(metric in metrics) {
    scenario<-sub('^(AUC|auc)_','',metric)
    d<-half_input[half_input$scenario==scenario,]
    stopifnot(nrow(d)==50000L)
    order_key<-paste(rep(ids,1000),rep(0:999,each=50))
    ii<-match(order_key,paste(d$plot_id,d$draw_id))
    stopifnot(!anyNA(ii))
    d<-d[ii,]
    full<-metric_data(metric)
    full_matrix<-matrix(d$auc,50,1000)
    stopifnot(max(abs((full_matrix-full$center)/full$scale-full$Y))<1e-9)
    for(half in names(half_labels)) {
      tick<-proc.time()[['elapsed']]
      Y<-(matrix(d[[half_labels[[half]]]],50,1000)-full$center)/full$scale
      post<-posterior_weights(grid,Y)
      bd<-boundary_summary(grid,post);bd$metric<-metric;bd$half<-half
      stopifnot(max(bd$sigma_low_band_mass)<1e-6,max(bd$sigma_upper_band_mass)<1e-6,
        max(bd$tau_upper_band_mass)<1e-5)
      precision_boundaries[[paste(metric,half)]]<-bd
      rows<-lapply(seq_len(1000),function(j) {
        fit<-mixture_summary(grid,post$weights[,j],post$U[,j])
        out<-fit$summary;out$metric<-metric;out$half<-half;out$iteration<-j-1L
        out$model_type<-if(j==1)'observed'else'null';out$n<-50L
        out$response_center<-full$center;out$response_scale<-full$scale
        out
      })
      ss<-do.call(rbind,rows)
      precision_summaries[[paste(metric,half)]]<-ss
      pf<-posterior_weights(fine,Y[,selected_models+1L,drop=FALSE])
      for(k in seq_along(selected_models)) {
        mi<-selected_models[k]
        fs<-mixture_summary(fine,pf$weights[,k],pf$U[,k])$summary
        bs<-ss[ss$iteration==mi,]
        cc<-data.frame(metric,half,iteration=mi,term=term_names,
          mean_difference=fs$mean-bs$mean,median_difference=fs$median-bs$median,
          q025_difference=fs$q025-bs$q025,q975_difference=fs$q975-bs$q975,
          max_difference_over_posterior_sd=pmax(abs(fs$mean-bs$mean),abs(fs$median-bs$median),
            abs(fs$q025-bs$q025),abs(fs$q975-bs$q975))/fs$sd)
        stopifnot(max(cc$max_difference_over_posterior_sd)<.01)
        precision_convergence[[paste(metric,half,k)]]<-cc
      }
      precision_timing[[paste(metric,half)]]<-data.frame(metric,half,models=1000L,
        elapsed_seconds=proc.time()[['elapsed']]-tick)
      cat('Precision medians completed:',metric,half,'\n')
    }
  }
  ps<-do.call(rbind,precision_summaries)
  tail_results<-drift_results<-list()
  empirical_tail<-function(reference,target) {
    below<-sum(reference<=target);above<-sum(reference>=target)
    c(lower_count=below,upper_count=above,
      lower_tail=(1+below)/1000,upper_tail=(1+above)/1000,
      two_sided=min(1,2*min((1+below)/1000,(1+above)/1000)))
  }
  for(metric in metrics) {
    formal_path<-file.path(outdir,paste0(metric,'_summary.csv'))
    if(!file.exists(formal_path))stop('Run formal full-1000 AUC posterior first: ',metric)
    full_summary<-read.csv(formal_path,check.names=FALSE)
    stopifnot(nrow(full_summary)==4000L)
    for(term in term_names[term_names!='(Intercept)']) {
      ff<-full_summary[full_summary$term==term,]
      formal_obs<-ff$median[ff$iteration==0]
      full_null<-ff$median[match(1:999,ff$iteration)]
      for(half in names(half_labels)) {
        hh<-ps[ps$metric==metric & ps$half==half & ps$term==term,]
        half_obs<-hh$median[hh$iteration==0]
        half_null<-hh$median[match(1:999,hh$iteration)]
        delta<-half_null-full_null
        drift_results[[paste(metric,term,half)]]<-data.frame(metric,term,half,
          observed_median_drift=half_obs-formal_obs,
          mean_null_median_drift=mean(delta),median_absolute_null_median_drift=median(abs(delta)),
          q95_absolute_null_median_drift=unname(quantile(abs(delta),.95)),
          maximum_absolute_null_median_drift=max(abs(delta)),
          null_median_correlation=cor(full_null,half_null),
          full_null_reference_sd=sd(full_null))
        for(target_type in c('fixed_full_observed','half_observed')) {
          target<-if(target_type=='fixed_full_observed')formal_obs else half_obs
          tt<-empirical_tail(half_null,target)
          full_tt<-empirical_tail(full_null,formal_obs)
          tail_results[[paste(metric,term,half,target_type)]]<-data.frame(metric,term,half,
            observed_reference=target_type,target_median=target,full_observed_median=formal_obs,
            half_observed_median=half_obs,as.list(tt),
            full_two_sided=unname(full_tt['two_sided']),
            two_sided_change=unname(tt['two_sided']-full_tt['two_sided']),
            half_reference_q025=unname(quantile(half_null,.025)),
            half_reference_q975=unname(quantile(half_null,.975)))
        }
      }
    }
  }
  write.csv(ps,file.path(root,'results/diagnostics','bayes_auc_precision_posterior_summary.csv'),row.names=FALSE)
  write.csv(do.call(rbind,precision_boundaries),file.path(root,'results/diagnostics','bayes_auc_precision_boundary_mass.csv'),row.names=FALSE)
  write.csv(do.call(rbind,precision_convergence),file.path(root,'results/diagnostics','bayes_auc_precision_grid_convergence.csv'),row.names=FALSE)
  write.csv(do.call(rbind,precision_timing),file.path(root,'results/diagnostics','bayes_auc_precision_timing.csv'),row.names=FALSE)
  write.csv(do.call(rbind,drift_results),file.path(root,'results/diagnostics','bayes_auc_precision_median_drift.csv'),row.names=FALSE)
  write.csv(do.call(rbind,tail_results),file.path(root,'results/diagnostics','bayes_auc_precision_empirical_tails.csv'),row.names=FALSE)
  stopifnot(identical(hashes,vapply(paths,function(p)digest(file=p,algo='sha256'),character(1))),
    identical(half_hash,digest(file=input_path,algo='sha256')))
  writeLines(c('First and last 500 independent simulation replicates per plot, null network and parameter setting are analyzed separately.',
    'Both half analyses retain the original full-observed response centering and SD, design, priors and quadrature method.',
    'All 999 null networks are retained in each half; observations remain 50 plots per model. No posterior draw resampling or network regeneration is used.',
    'Primary sensitivity compares each half null-median reference distribution against the fixed formal full-1000 observed posterior median. A secondary check also uses each half observed posterior median.',
    'Empirical tails use (1+count)/1000, and two-sided values are min(1,2*min(lower,upper)). These precision diagnostics are unadjusted; the main formal comparison retains its pre-specified multiple-testing procedure.',
    'Formal full-1000 posterior summaries and draws are neither replaced nor modified by this check.'),
    file.path(root,'results/diagnostics','bayes_auc_precision_methods.txt'))
  write.csv(data.frame(role=c(names(paths),'auc_halves'),path=c(unname(paths),input_path),
    sha256=c(unname(hashes),half_hash)),file.path(root,'results/diagnostics','bayes_auc_precision_source_fingerprints.csv'),row.names=FALSE)
  cat('AUC simulation-precision sensitivity finished; formal posteriors unchanged.\n')
  quit(save='no',status=0L)
}
fine<-NULL;all_summary<-list();boundary_rows<-list();convergence_rows<-list();timing_rows<-list();ppc_checks<-list()
validation_models<-c(0L,1L,250L,500L,750L,999L)
if(stan_check) {
  suppressPackageStartupMessages(library(rstan))
  rstan_options(auto_write=FALSE)
  stan_model<-rstan::stan_model(file=file.path(root,'code','gaussian_random_intercept.stan'))
}
stan_rows<-list();stan_diagnostics<-list()
for(metric in metrics) {
  tick<-proc.time()[['elapsed']];md<-metric_data(metric)
  Y<-md$Y
  if(benchmark)Y<-Y[,validation_models+1L,drop=FALSE]
  post<-posterior_weights(grid,Y)
  bd<-boundary_summary(grid,post);bd$metric<-metric
  if(benchmark)bd$model_index<-validation_models
  stopifnot(max(bd$sigma_low_band_mass)<1e-6,max(bd$sigma_upper_band_mass)<1e-6,
    max(bd$tau_upper_band_mass)<1e-5)
  boundary_rows[[metric]]<-bd
  summaries<-vector('list',ncol(Y))
  sample_array<-if(!benchmark)array(NA_real_,c(ndraw,ncol(X),ncol(Y)),
    dimnames=list(NULL,term_names,c('observed',paste0('null_',1:999))))else NULL
  for(j in seq_len(ncol(Y))) {
    model_index<-if(benchmark)validation_models[j]else j-1L
    fit<-mixture_summary(grid,post$weights[,j],post$U[,j],if(benchmark)0L else ndraw,
      master_seed+match(metric,known_metrics)*10000L+model_index)
    fit$summary$metric<-metric;fit$summary$iteration<-model_index
    fit$summary$model_type<-if(model_index==0)'observed'else'null'
    fit$summary$n<-50L;fit$summary$county_levels<-6L
    fit$summary$response_center<-md$center;fit$summary$response_scale<-md$scale
    fit$summary$quadrature_discarded_mass<-fit$discarded_mass
    summaries[[j]]<-fit$summary
    if(!benchmark)sample_array[,,j]<-fit$draws
    if(!benchmark && model_index==0L) {
      ppc<-observed_ppc(fit,Y[,j],md$center,md$scale,
        master_seed+match(metric,known_metrics)*10000L+9000L)
      write.csv(ppc,file.path(outdir,paste0(metric,'_observed_ppc.csv')),row.names=FALSE)
      ppc_checks[[metric]]<-data.frame(metric,n=50L,posterior_predictive_draws=ndraw,
        within_95_predictive_interval=mean(ppc$observed_standardized>=ppc$predictive_q025_standardized &
          ppc$observed_standardized<=ppc$predictive_q975_standardized),
        residual_RMSE_standardized=sqrt(mean(ppc$residual_standardized^2)),
        note='In-sample posterior predictive diagnostic, not out-of-sample coverage')
    }
  }
  summary<-do.call(rbind,summaries);rownames(summary)<-NULL
  if(is.null(fine))fine<-build_grid(fine_n)
  select<-if(benchmark)seq_len(ncol(Y))else validation_models+1L
  pf<-posterior_weights(fine,Y[,select,drop=FALSE])
  for(k in seq_along(select)) {
    model_index<-validation_models[k]
    fs<-mixture_summary(fine,pf$weights[,k],pf$U[,k])$summary
    bs<-summary[summary$iteration==model_index,]
    stopifnot(identical(bs$term,fs$term))
    cc<-data.frame(metric,iteration=model_index,term=term_names,
      coarse_grid=grid_n,fine_grid=fine_n,
      mean_difference=fs$mean-bs$mean,sd_difference=fs$sd-bs$sd,
      median_difference=fs$median-bs$median,q025_difference=fs$q025-bs$q025,
      q975_difference=fs$q975-bs$q975,
      max_difference_over_posterior_sd=pmax(abs(fs$mean-bs$mean),abs(fs$median-bs$median),
        abs(fs$q025-bs$q025),abs(fs$q975-bs$q975))/fs$sd)
    convergence_rows[[paste(metric,k)]]<-cc
    if(max(cc$max_difference_over_posterior_sd)>.01)
      stop('Quadrature refinement differs by >1% of posterior SD: ',metric,' model ',model_index,
        '. Increase --grid and --fine-grid before formal reporting.')
  }
  if(stan_check)for(model_index in c(0L,1L)) {
    ypos<-if(benchmark)match(model_index,validation_models)else model_index+1L
    sf<-rstan::sampling(stan_model,data=list(N=50,K=4,J=6,X=X,
      county=as.integer(design_data$county),y=Y[,ypos],beta_sd=beta_sd),
      chains=4,iter=4000,warmup=2000,cores=2,seed=master_seed+1000L+model_index,
      control=list(adapt_delta=.999,max_treedepth=14),refresh=0)
    ss<-rstan::summary(sf,pars=c('beta','sigma','tau'))$summary
    pp<-rstan::get_sampler_params(sf,inc_warmup=FALSE)
    div<-sum(vapply(pp,function(a)sum(a[,'divergent__']),numeric(1)))
    tree<-sum(vapply(pp,function(a)sum(a[,'treedepth__']>=14),numeric(1)))
    bfmi<-vapply(pp,function(a)mean(diff(a[,'energy__'])^2)/var(a[,'energy__']),numeric(1))
    diagrow<-data.frame(metric,iteration=model_index,max_Rhat=max(ss[,'Rhat']),
      min_effective_samples=min(ss[,'n_eff']),divergences=div,max_treedepth_hits=tree,
      minimum_EBFMI=min(bfmi),adapt_delta=.999,max_treedepth=14L,
      chains=4L,iterations_per_chain=4000L,warmup_per_chain=2000L)
    stan_diagnostics[[paste(metric,model_index)]]<-diagrow
    beta<-rstan::extract(sf,pars='beta')$beta
    target<-summary[summary$iteration==model_index,]
    sq<-apply(beta,2,quantile,probs=c(.025,.5,.975))
    stan_rows[[paste(metric,model_index)]]<-data.frame(metric,iteration=model_index,term=term_names,
      quadrature_mean=target$mean,stan_mean=colMeans(beta),stan_mean_mcse=ss[1:4,'se_mean'],
      quadrature_median=target$median,stan_median=sq[2,],
      quadrature_q025=target$q025,stan_q025=sq[1,],quadrature_q975=target$q975,stan_q975=sq[3,],
      quadrature_sd=target$sd,stan_sd=apply(beta,2,sd),
      mean_difference_over_posterior_sd=(colMeans(beta)-target$mean)/target$sd)
    saveRDS(sf,file.path(root,'results/diagnostics',paste0('bayes_stan_',metric,'_',model_index,'.rds')))
  }
  timing_rows[[metric]]<-data.frame(metric,models=ncol(Y),draws_per_model=if(benchmark)0L else ndraw,
    elapsed_seconds=proc.time()[['elapsed']]-tick)
  if(!benchmark) {
    write.csv(summary,file.path(outdir,paste0(metric,'_summary.csv')),row.names=FALSE)
    saveRDS(list(draws=sample_array,metric=metric,terms=term_names,iterations=0:999,
      method='Independent draws from separate quadrature posterior mixtures',
      response_center=md$center,response_scale=md$scale,
      n=50L,county_levels=6L,priors=list(beta_sd=2.5,sigma_sd=1,tau_sd=1)),
      file.path(outdir,paste0(metric,'_draws.rds')),compress=FALSE)
  }
  all_summary[[metric]]<-summary
  cat('Completed',metric,':',ncol(Y),'separate models in',timing_rows[[metric]]$elapsed_seconds,'seconds.\n')
}
prefix<-if(benchmark)'bayes_benchmark_'else'bayes_'
write.csv(do.call(rbind,all_summary),file.path(root,'results/diagnostics',paste0(prefix,'posterior_summary.csv')),row.names=FALSE)
write.csv(do.call(rbind,boundary_rows),file.path(root,'results/diagnostics',paste0(prefix,'boundary_mass.csv')),row.names=FALSE)
write.csv(do.call(rbind,convergence_rows),file.path(root,'results/diagnostics',paste0(prefix,'grid_convergence.csv')),row.names=FALSE)
write.csv(do.call(rbind,timing_rows),file.path(root,'results/diagnostics',paste0(prefix,'timing.csv')),row.names=FALSE)
if(length(ppc_checks))write.csv(do.call(rbind,ppc_checks),
  file.path(root,'results/diagnostics',paste0(prefix,'observed_ppc_checks.csv')),row.names=FALSE)
if(stan_check) {
  write.csv(do.call(rbind,stan_rows),file.path(root,'results/diagnostics',paste0(prefix,'stan_comparison.csv')),row.names=FALSE)
  write.csv(do.call(rbind,stan_diagnostics),file.path(root,'results/diagnostics',paste0(prefix,'stan_diagnostics.csv')),row.names=FALSE)
}
stopifnot(identical(hashes,vapply(paths,function(p)digest(file=p,algo='sha256'),character(1))))
write.csv(data.frame(role=names(paths),path=unname(paths),sha256=unname(hashes)),
  file.path(root,'results/diagnostics',paste0(prefix,'source_fingerprints.csv')),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(root,'results/diagnostics',paste0(prefix,'session_info.txt')))
cat('Finished. Numerical posterior medians, not Monte Carlo medians, are in the summary tables.\n')
