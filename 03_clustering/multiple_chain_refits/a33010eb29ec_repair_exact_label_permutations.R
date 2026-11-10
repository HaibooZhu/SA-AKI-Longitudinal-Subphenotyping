# Iterative Stephens objective using already exact probabilities; new private output only.
args<-commandArgs(trailingOnly=TRUE);root<-normalizePath(args[1],mustWork=TRUE)
batch<-args[2];tag<-args[3]
.libPaths(c(file.path(dirname(root),'R_libs_443'),.libPaths()))
library(jsonlite);library(Rcpp);library(digest);library(coda)
sourceCpp(args[4],cacheDir=file.path(root,'native_score_cache'),showOutput=FALSE)
plan<-fromJSON(file.path(root,'plans',batch,'batch_plan.json'),simplifyVector=FALSE)
pd<-file.path(root,'plans',tag);stopifnot(!dir.exists(pd));dir.create(pd)
newjobs<-list();audits<-list()
for(job in plan$jobs) {
  src<-file.path(root,'runs',job$name);s<-fromJSON(file.path(src,'status.json'))
  if(s$status!='COMPLETED_SAMPLING_NOT_CONVERGENCE_VERDICT') {newjobs[[length(newjobs)+1L]]<-job;next}
  x<-readRDS(file.path(src,'membership_draws.rds'));k<-s$K;M<-nrow(x$prob);N<-nrow(x$mean)
  stopifnot(ncol(x$prob)==N*k,all(is.finite(x$prob)),all(x$prob>=0&x$prob<=1))
  original_mean<-x$mean;prob<-x$prob;rm(x);gc()
  orders<-matrix(rep(seq_len(k),each=M),M,k);iterations<-list();converged<-FALSE
  objective<-function(q)-M*sum(q[q>0]*log(q[q>0]))
  q<-matrix(colMeans(prob),N,k,byrow=TRUE);initial_objective<-objective(q)
  for(iter in seq_len(100L)) {
    a<-audit_exact_label_objective(prob,q);ord<-a$per_draw_new_to_old_order
    changed<-rowSums(ord!=matrix(rep(seq_len(k),each=M),M,k))>0
    if(!any(changed)){converged<-TRUE;break}
    before<-objective(q);prob<-reorder_draw_blocks(prob,ord,k,TRUE)
    for(m in which(changed))orders[m,]<-orders[m,ord[m,]]
    q<-matrix(colMeans(prob),N,k,byrow=TRUE);after<-objective(q)
    stopifnot(after<=before+1e-10*(1+abs(before)))
    iterations[[length(iterations)+1L]]<-list(iteration=iter,changed_draws=sum(changed),objective_before=before,objective_after=after)
  }
  stopifnot(converged)
  changed<-rowSums(orders!=matrix(rep(seq_len(k),each=M),M,k))>0
  record<-list(source_job=job$name,iterations=iterations,iterations_with_changes=length(iterations),
    draws=M,draws_relabelled=sum(changed),initial_objective=initial_objective,final_objective=objective(q),
    stationary_at_relative_tolerance=1e-10,global_optimum_proven=FALSE,parameters_and_probabilities_same_permutation=TRUE,
    no_new_MCMC=TRUE)
  if(any(changed)) {
    name<-paste(job$name,tag,sep='__');dest<-file.path(root,'runs',name);stopifnot(!dir.exists(dest));dir.create(dest)
    xold<-readRDS(file.path(src,'membership_draws.rds'));oldpars<-readRDS(file.path(src,'parameter_chains.rds'))
    pars<-oldpars
    for(key in c('weights','means','sd','cor','covariance'))pars[[key]]<-reorder_draw_blocks(oldpars[[key]],orders,k,FALSE)
    # All component parameters and probabilities recover the exact original draws under the inverse permutation.
    inv<-t(apply(orders,1,order));stopifnot(identical(reorder_draw_blocks(prob,inv,k,TRUE),unname(xold$prob)))
    for(key in c('weights','means','sd','cor','covariance'))
      stopifnot(identical(reorder_draw_blocks(pars[[key]],inv,k,FALSE),unname(oldpars[[key]])))
    stopifnot(identical(pars$deviance,oldpars$deviance),identical(pars$residual_sd,oldpars$residual_sd))
    med<-matrix(apply(prob,2,median),N,k,byrow=TRUE);hard<-max.col(q,ties.method='first')
    stopifnot(max(abs(rowSums(q)-1))<1e-9)
    # Individual posterior mean random effects are label-invariant, but keep their provenance explicit.
    saveRDS(list(prob=prob,mean=q,median=med,patient_order=xold$patient_order,
      posterior_mean_profile=xold$posterior_mean_profile),file.path(dest,'membership_draws.rds'),compress=FALSE)
    saveRDS(pars,file.path(dest,'parameter_chains.rds'),compress=FALSE)
    saveRDS(list(new_to_source_order=orders,source_metadata=file.path(src,'relabel_metadata.rds'),
      source_job=job$name),file.path(dest,'exact_relabel_metadata.rds'),compress=FALSE)
    write.csv(data.frame(stay_id=xold$patient_order,group=hard,max_probability=apply(q,1,max)),file.path(dest,'assignments.csv'),row.names=FALSE)
    for(f in c('initial_values.rds','input_contract.json','sessionInfo.txt','exact_marginal_score.rds','exact_score_audit.json'))
      if(file.exists(file.path(src,f)))stopifnot(file.copy(file.path(src,f),file.path(dest,f),overwrite=FALSE))
    oldaudit<-fromJSON(file.path(src,'membership_numerics_audit.json'))
    oldaudit$package_label_permutations_preserved<-FALSE
    oldaudit$exact_probability_permutations_iteratively_reoptimized<-TRUE
    oldaudit$source_audit<-file.path(src,'membership_numerics_audit.json')
    write_json(oldaudit,file.path(dest,'membership_numerics_audit.json'),auto_unbox=TRUE,pretty=TRUE,digits=14)
    allpar<-do.call(cbind,pars[names(pars)!='covariance'])
    diagone<-function(v) {e<-try(coda::effectiveSize(coda::mcmc(v)),silent=TRUE);g<-try(coda::geweke.diag(coda::mcmc(v))$z,silent=TRUE)
      c(ESS=if(inherits(e,'try-error'))NA_real_ else unname(e),Geweke=if(inherits(g,'try-error'))NA_real_ else unname(g))}
    ds<-t(apply(allpar,2,diagone));write.csv(ds,file.path(dest,'single_chain_diagnostics.csv'))
    s$job<-name;s$source_sampling_job<-job$name;s$raw_fit_path<-file.path(src,'raw_fit.rds')
    s$final_class_sizes<-tabulate(hard,k);s$minimum_single_chain_coda_ESS<-min(ds[,'ESS'],na.rm=TRUE)
    s$geweke_flag_fraction<-mean(abs(ds[,'Geweke'])>1.96,na.rm=TRUE)
    s$exact_probability_labels_reoptimized<-TRUE;s$independent_additional_chain<-FALSE
    record$changed_mean_allocations<-sum(hard!=max.col(original_mean,ties.method='first'))
    record$inverse_permutation_recovers_original_exactly<-TRUE;record$label_invariant_scores_unchanged<-TRUE
    write_json(s,file.path(dest,'status.json'),auto_unbox=TRUE,pretty=TRUE,digits=14,na='null')
    write_json(record,file.path(dest,'exact_relabel_audit.json'),auto_unbox=TRUE,pretty=TRUE,digits=14)
    job$name<-name
    rm(xold,oldpars,pars,allpar,ds)
  }
  newjobs[[length(newjobs)+1L]]<-job;audits[[length(audits)+1L]]<-record
  write_json(list(source_batch=batch,jobs_processed=length(newjobs),no_new_MCMC=TRUE,audits=audits),
    file.path(pd,'repair_progress.json'),auto_unbox=TRUE,pretty=TRUE,digits=14)
  rm(prob,q);gc()
}
newplan<-plan;newplan$batch_name<-tag;newplan$jobs<-newjobs;newplan$source_sampling_batch<-batch
newplan$postprocessing_only<-TRUE
write_json(newplan,file.path(pd,'batch_plan.json'),auto_unbox=TRUE,pretty=TRUE)
write_json(list(source_batch=batch,jobs=length(newjobs),no_new_MCMC=TRUE,
  repaired_chains=sum(vapply(audits,function(a)a$draws_relabelled>0,logical(1))),audits=audits,
  all_completed_chains_stationary=TRUE,global_optimum_proven=FALSE),
  file.path(pd,'repair_receipt.json'),auto_unbox=TRUE,pretty=TRUE,digits=14)
cat(toJSON(list(jobs=length(newjobs),no_new_MCMC=TRUE,all_stationary=TRUE),auto_unbox=TRUE),'\n')
