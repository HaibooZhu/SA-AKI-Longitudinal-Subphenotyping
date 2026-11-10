#!/usr/bin/env Rscript
# One genuinely initialized chain. Patient data/model objects remain on server.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==4L)
root <- normalizePath(args[1],mustWork=TRUE)
spec_path <- normalizePath(args[2],mustWork=TRUE)
chain_index <- as.integer(args[3]); profile <- args[4]
.libPaths(c(file.path(dirname(root),'R_libs_443'),.libPaths()))
suppressPackageStartupMessages(library(mixAK))
suppressPackageStartupMessages(library(coda))
suppressPackageStartupMessages(library(jsonlite))
suppressPackageStartupMessages(library(digest))
spec <- fromJSON(spec_path,simplifyVector=TRUE)
K <- as.integer(spec$K); seed <- 2026101800L+chain_index
family <- c('kmeans','pca','farthest','balanced_random')[ceiling(chain_index/2)]
stopifnot(K %in% 2:4,chain_index %in% 1:8)
profiles <- list(probe=c(burn=20L,keep=20L,thin=1L,info=20L),
                 pilot=c(burn=2000L,keep=1000L,thin=10L,info=500L),
                 smoke=c(burn=200L,keep=8000L,thin=1L,info=1000L),
                 base=c(burn=40000L,keep=8000L,thin=50L,info=2000L),
                 extended=c(burn=80000L,keep=16000L,thin=50L,info=4000L),
                 r1depth=c(burn=50L,keep=2000L,thin=50L,info=500L),
                 quick=c(burn=4000L,keep=2000L,thin=50L,info=1000L))
stopifnot(profile %in% names(profiles))
job <- sprintf('%s__%s__K%d__c%d__%s',spec$cohort,spec$scenario,K,chain_index,profile)
if(!is.null(spec$run_tag))job<-paste(job,spec$run_tag,sep='__')
out <- file.path(root,'runs',job)
if(dir.exists(out))stop('Refusing to overwrite existing job directory')
dir.create(out,recursive=TRUE,mode='0700')
jwrite <- function(x,p)write_json(x,file.path(out,p),auto_unbox=TRUE,pretty=TRUE,digits=14,na='null')
started <- Sys.time(); warning_seen <- character()
message('START ',job,' ',as.character(started))
jwrite(list(status='RUNNING',job=job,pid=Sys.getpid(),start=as.character(started),
            profile=profile,seed=seed,family=family,K=K),'status.json')
result <- tryCatch(withCallingHandlers({
  stopifnot(identical(as.character(packageVersion('mixAK')),'5.8'),getRversion()=='4.4.3')
  stopifnot(digest(file=spec$path,algo='sha256')==spec$sha256)
  features <- as.character(spec$features)
  df <- read.csv(spec$path,check.names=FALSE,na.strings=c('NA',''))
  stopifnot(all(c('stay_id','time',features) %in% names(df)),!anyNA(df[c('stay_id','time')]))
  df <- df[order(df$stay_id,df$time),c('stay_id','time',features),drop=FALSE]
  stopifnot(!anyDuplicated(df[c('stay_id','time')]))
  # Deliberately do NOT use complete.cases: each response retains its own observations.
  has_response <- rowSums(!is.na(df[features]))>0
  all_empty_removed <- sum(!has_response)
  df <- df[has_response,,drop=FALSE]
  y <- df[,features,drop=FALSE]; nr <- length(features); d <- 2L*nr
  stopifnot(all(vapply(y,function(v)all(is.finite(v)|is.na(v)),logical(1))))
  ids <- sort(unique(df$stay_id)); I <- length(ids)
  x <- setNames(rep(list('empty'),nr),features)
  z <- setNames(lapply(features,function(f)df$time),features)
  dd <- mixAK:::GLMM_MCMCdata(y=y,dist='gaussian',id=df$stay_id,x=x,z=z,random.intercept=rep(TRUE,nr))
  stopifnot(identical(as.numeric(dd$id),as.numeric(df$stay_id)),
            isTRUE(all.equal(as.matrix(dd$y),as.matrix(y),check.attributes=FALSE)))
  set.seed(2026101800L)
  ifit <- do.call(mixAK:::GLMM_MCMCifit,c(list(do.init=TRUE,na.complete=FALSE),
    dd[c('y','dist','id','time','x','z','random.intercept','xempty','zempty','Rc','Rd','p','p_fi','q','q_ri','lalpha','dimb')]))
  scale_b <- mixAK:::GLMM_MCMCscale.b(dimb=d,iEranefVec=ifit$iEranefVec,iSDranefVec=ifit$iSDranefVec)
  prior_b <- mixAK:::GLMM_MCMCprior.b(prior.b=list(Kmax=K),scale.b=scale_b,dimb=d,
                                    iEranefVec=ifit$iEranefVec,iSDranefVec=ifit$iSDranefVec)$prior.b
  prior_eps <- mixAK:::GLMM_MCMCprior.eps(Rc=dd$Rc,isigma=ifit$isigma,is.sigma=ifit$is.sigma)$prior.eps
  stopifnot(all(is.finite(unlist(scale_b))),all(scale_b$scale>0))
  # OLS from observed responses only, population regression fallback only for starts.
  regress <- function(v,t,fallback) {
    ix<-which(!is.na(v));if(!length(ix))return(fallback)
    if(length(unique(t[ix]))<2)return(c(mean(v[ix])-fallback[2]*mean(t[ix]),fallback[2]))
    as.numeric(coef(lm(v[ix]~t[ix])))
  }
  global <- lapply(features,function(f)regress(df[[f]],df$time,c(mean(df[[f]],na.rm=TRUE),0)))
  rows <- split(seq_len(nrow(df)),factor(df$stay_id,levels=ids))
  b0 <- t(vapply(rows,function(ix)unlist(lapply(seq_along(features),function(v)
    regress(df[[features[v]]][ix],df$time[ix],global[[v]]))),numeric(d)))
  stopifnot(nrow(b0)==I,all(is.finite(b0)))
  init_shift <- apply(b0,2,median)
  init_scale <- apply(b0,2,function(v){s<-mad(v);if(!is.finite(s)||s<1e-10)s<-sd(v);if(!is.finite(s)||s<1e-10)s<-1;s})
  bs <- sweep(sweep(b0,2,init_shift,'-'),2,init_scale,'/')
  set.seed(seed)
  if(family=='kmeans') {
    km<-kmeans(bs,centers=K,nstart=20,iter.max=200,algorithm='Lloyd');r<-km$cluster
    centers<-km$centers;perturb<-0.1;variance<-0.5
  } else if(family=='pca') {
    pc<-prcomp(bs,center=TRUE,scale.=FALSE)$x[,1]
    ord<-order(pc,runif(I));r<-integer(I);r[ord]<-pmin(K,ceiling(seq_len(I)*K/I))
    centers<-t(vapply(1:K,function(k)colMeans(bs[r==k,,drop=FALSE]),numeric(d)))
    perturb<-0.2;variance<-1
  } else if(family=='farthest') {
    chosen<-sample.int(I,1);delta<-rep(Inf,I)
    while(length(chosen)<K) {
      delta<-pmin(delta,rowSums(sweep(bs,2,bs[tail(chosen,1),],'-')^2))
      delta[chosen]<- -Inf;chosen<-c(chosen,which.max(delta))
    }
    centers<-bs[chosen,,drop=FALSE]
    distances<-sapply(1:K,function(k)rowSums(sweep(bs,2,centers[k,],'-')^2))
    r<-max.col(-distances,ties.method='first');perturb<-0.8;variance<-4
  } else {
    r<-sample(rep(1:K,length.out=I));centers<-matrix(rnorm(K*d,0,1.5),K,d)
    perturb<-0.8;variance<-9
  }
  stopifnot(all(tabulate(r,K)>0))
  centers<-centers+matrix(rnorm(K*d,0,perturb),K,d)
  raw_mu<-sweep(sweep(centers,2,init_scale,'*'),2,init_shift,'+')
  mu<-sweep(sweep(raw_mu,2,scale_b$shift,'-'),2,scale_b$scale,'/')
  V<-diag(variance*(init_scale/scale_b$scale)^2,d)
  init_b<-list(b=b0,K=K,w=tabulate(r,nbins=K)/I,mu=mu,
               Sigma=do.call(rbind,rep(list(V),K)),r=r)
  init_eps<-mixAK:::GLMM_MCMCinit.eps(prior.eps=prior_eps,Rc=nr,isigma=ifit$isigma[ifit$is.sigma],number='')
  # Keep full initial values private; aggregate receipt contains no patient coefficients/IDs.
  saveRDS(list(init.b=init_b,init.eps=init_eps,scale.b=scale_b,prior.b=prior_b,prior.eps=prior_eps,
    init.coefficient.scaling=list(shift=init_shift,scale=init_scale),RNG=.Random.seed,
    patient_order=ids),file.path(out,'initial_values.rds'),compress=FALSE)
  contract<-list(rows=nrow(df),admissions=I,features=features,observed=as.list(colSums(!is.na(y))),
    response_missing=as.list(colSums(is.na(y))),all_empty_removed=all_empty_removed,
    input_index_preserved=TRUE,initial_class_sizes=tabulate(r,K),family=family,
    input_sha256=spec$sha256,initial_values_sha256=digest(file=file.path(out,'initial_values.rds'),algo='sha256'),
    model_scale=scale_b,initial_center_min_distance=min(as.numeric(dist(centers))),
    prior_b_sha256=digest(prior_b,algo='sha256'),prior_eps_sha256=digest(prior_eps,algo='sha256'))
  jwrite(contract,'input_contract.json')
  writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
  # Capture the original package's C-interface arguments for independent Gaussian
  # likelihood/PED verification. No transition or likelihood code is changed.
  fitfun<-mixAK::GLMM_MCMC
  fb<-as.list(body(fitfun))
  stopifnot(identical(fb[[length(fb)]],quote(return(RET))))
  body(fitfun)<-as.call(c(fb[-length(fb)],list(quote(RET$R2_Cpar <- Cpar),quote(return(RET)))))
  sampling_started<-Sys.time()
  fit<-fitfun(y=y,dist='gaussian',id=df$stay_id,x=x,z=z,random.intercept=rep(TRUE,nr),
    scale.b=scale_b,prior.b=prior_b,prior.eps=prior_eps,init.b=init_b,init.eps=init_eps,
    nMCMC=profiles[[profile]],store=c(b=FALSE),PED=FALSE,parallel=FALSE,silent=TRUE)
  sampling_seconds<-as.numeric(difftime(Sys.time(),sampling_started,units='secs'))
  # Save a raw checkpoint before potentially memory-intensive re-labelling.
  saveRDS(fit,file.path(out,'raw_fit.rds'),compress=FALSE)
  if(isTRUE(spec$postprocess_semaphore)) {
    jwrite(list(pid=Sys.getpid(),sampling_seconds=sampling_seconds,ready=TRUE),'ready_for_postprocess.json')
    while(!file.exists(file.path(out,'postprocess_granted.json')))Sys.sleep(2)
  }
  exact_score<-NULL
  if(!is.null(spec$score_cpp)) {
    stopifnot(digest(file=spec$score_cpp,algo='sha256')==spec$score_cpp_sha256,
              digest(file=spec$score_adapter,algo='sha256')==spec$score_adapter_sha256)
    source(spec$score_adapter)
    Rcpp::sourceCpp(spec$score_cpp,cacheDir=file.path(root,'native_score_cache'),showOutput=FALSE)
    exact_score<-exact_score_model(fit,df,features)
    saveRDS(exact_score,file.path(out,'exact_marginal_score.rds'),compress=FALSE)
    jwrite(list(mean_exact_deviance=mean(exact_score$deviance),
      mean_package_deviance=mean(fit$Deviance),
      maximum_package_floor_replication_error=max(abs(exact_score$package_floor_prediction-fit$Deviance)),
      maximum_affected_admissions=max(exact_score$underflow_subject_counts),
      draws_with_density_floor=mean(exact_score$underflow_subject_counts>0)), 'exact_score_audit.json')
  }
  if(!is.null(spec$heldout_path)) {
    stopifnot(!is.null(exact_score),
      digest(file=spec$heldout_path,algo='sha256')==spec$heldout_sha256,
      digest(file=spec$heldout_patient_map,algo='sha256')==spec$heldout_patient_map_sha256,
      digest(file=spec$grouped_score,algo='sha256')==spec$grouped_score_sha256)
    source(spec$grouped_score)
    test<-read.csv(spec$heldout_path,check.names=FALSE,na.strings=c('NA',''))
    test<-test[order(test$stay_id,test$time),c('stay_id','time',features),drop=FALSE]
    stopifnot(!anyNA(test[c('stay_id','time')]),!anyDuplicated(test[c('stay_id','time')]),
      !any(test$stay_id %in% ids),all(rowSums(!is.na(test[features]))>0),
      all(vapply(test[features],function(v)all(is.finite(v)|is.na(v)),logical(1))))
    pmap<-read.csv(spec$heldout_patient_map,colClasses=c(stay_id='numeric',patient_id='character'))
    test_score<-exact_score_model(fit,test,features,keep_subject_draws=TRUE)
    patient_score<-group_patient_predictive(test_score$subject_loglik,sort(unique(test$stay_id)),pmap)
    saveRDS(patient_score,file.path(out,'heldout_patient_predictive.rds'),compress=FALSE)
    jwrite(list(fold=spec$fold,admissions=patient_score$admissions,patients=patient_score$patients,
      draws=patient_score$draws,total_log_predictive=sum(patient_score$log_predictive),
      trained_using_heldout=FALSE,patient_overlap=spec$patient_overlap,
      joint_admissions_before_draw_averaging=TRUE,selection_of_local_mode_by_test_score=FALSE),
      'heldout_score_receipt.json')
    rm(test_score,patient_score,test,pmap);gc()
  }
  fit<-NMixRelabel(fit,type='stephens',keep.comp.prob=TRUE)
  # Re-labelling is a permutation, not a model refit. Recompute the observation-
  # conditional probabilities in the log domain after applying that permutation.
  package_mean_probability<-fit$poster.comp.prob
  fit$comp.prob<-NULL;fit$comp.prob_b<-NULL;fit$quant.comp.prob<-NULL;fit$quant.comp.prob_b<-NULL;gc()
  membership_score<-exact_score_model(fit,df,features,keep_component_draws=TRUE,relabel=TRUE)
  membership_prob<-membership_score$component_probabilities
  prob<-matrix(colMeans(membership_prob),I,K,byrow=TRUE)
  stopifnot(identical(dim(prob),c(I,K)),all(is.finite(prob)),all(prob>=0&prob<=1+1e-12),
    max(abs(rowSums(prob)-1))<1e-9,
    max(abs(membership_score$deviance-exact_score$deviance))<1e-5)
  row_sum_error<-0
  for(j in seq_len(I))row_sum_error<-max(row_sum_error,max(abs(rowSums(membership_prob[,((j-1)*K+1):(j*K),drop=FALSE])-1)))
  stopifnot(row_sum_error<1e-9)
  jwrite(list(all_draws_probability_sum_verified=TRUE,maximum_draw_probability_sum_error=row_sum_error,
    package_zero_sum_mean_probability_rows=sum(rowSums(package_mean_probability)==0),
    package_nonunit_mean_probability_rows=sum(abs(rowSums(package_mean_probability)-1)>1e-8),
    assignment_rule='maximum posterior mean observation-conditional component probability',
    sampling_algorithm_unchanged=TRUE,package_label_permutations_preserved=TRUE),'membership_numerics_audit.json')
  median_prob<-matrix(apply(membership_prob,2,median),I,K,byrow=TRUE)
  rm(membership_score,package_mean_probability);gc()
  hard<-max.col(prob,ties.method='first')
  write.csv(data.frame(stay_id=ids,group=hard,max_probability=apply(prob,1,max)),
            file.path(out,'assignments.csv'),row.names=FALSE)
  chains<-lapply(c('w_b','mu_b','sd_b','cor_b','Sigma_b'),function(p)NMixChainComp(fit,relabel=TRUE,param=p))
  names(chains)<-c('weights','means','sd','cor','covariance')
  chains$deviance<-as.matrix(if(is.null(exact_score))fit$Deviance else exact_score$deviance)
  chains$residual_sd<-as.matrix(fit$sigma_eps)
  stopifnot(all(vapply(chains,function(v)all(is.finite(v)),logical(1))))
  saveRDS(chains,file.path(out,'parameter_chains.rds'),compress=FALSE)
  saveRDS(list(prob=membership_prob,mean=prob,median=median_prob,patient_order=ids,
               posterior_mean_profile=fit$poster.mean.profile),file.path(out,'membership_draws.rds'),compress=FALSE)
  saveRDS(list(order=fit$order_b,rank=fit$rank_b,scale.b=fit$scale.b,
               re_label=fit$relabel),file.path(out,'relabel_metadata.rds'))
  allpar<-do.call(cbind,chains[names(chains)!='covariance'])
  diagone<-function(v){a<-try(coda::effectiveSize(coda::mcmc(v)),silent=TRUE);g<-try(coda::geweke.diag(coda::mcmc(v))$z,silent=TRUE)
    c(ESS=if(inherits(a,'try-error'))NA_real_ else unname(a),Geweke=if(inherits(g,'try-error'))NA_real_ else unname(g))}
  ds<-t(apply(allpar,2,diagone));write.csv(ds,file.path(out,'single_chain_diagnostics.csv'))
  finish<-list(status='COMPLETED_SAMPLING_NOT_CONVERGENCE_VERDICT',job=job,cohort=spec$cohort,scenario=spec$scenario,
    K=K,seed=seed,chain_index=chain_index,family=family,profile=profile,
    nMCMC=as.list(profiles[[profile]]),scans=sum(profiles[[profile]][1:2])*profiles[[profile]][3],
    rows=nrow(df),admissions=I,features=features,initial_class_sizes=tabulate(r,K),
    final_class_sizes=tabulate(hard,K),mean_deviance=mean(chains$deviance),
    package_reported_mean_deviance=mean(fit$Deviance),exact_log_domain_deviance=!is.null(exact_score),
    minimum_single_chain_coda_ESS=min(ds[,'ESS'],na.rm=TRUE),
    geweke_flag_fraction=mean(abs(ds[,'Geweke'])>1.96,na.rm=TRUE),
    sampling_seconds=sampling_seconds,total_seconds=as.numeric(difftime(Sys.time(),started,units='secs')),
    input_sha256=spec$sha256,script_sha256=digest(file=sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]),algo='sha256'),
    package_versions=list(R=as.character(getRversion()),mixAK=as.character(packageVersion('mixAK'))),
    warnings=unique(warning_seen),new_cohort_validated=FALSE,reviewer_items=c(1,2,3),
    note='Cross-chain/local-mode and sensitivity diagnostics required; no automatic K or subtype claim.')
  jwrite(finish,'status.json');message('FINISHED ',job)
  finish
},warning=function(w){warning_seen<<-c(warning_seen,conditionMessage(w));invokeRestart('muffleWarning')}),
error=function(e){
  err<-list(status='FAILED',job=job,error=conditionMessage(e),warnings=unique(warning_seen),
            elapsed_seconds=as.numeric(difftime(Sys.time(),started,units='secs')))
  jwrite(err,'status.json');message('FAILED ',job,': ',conditionMessage(e));err
})
cat(toJSON(result,auto_unbox=TRUE,digits=12,na='null'),'\n')
quit(status=if(result$status=='FAILED')2L else 0L)
