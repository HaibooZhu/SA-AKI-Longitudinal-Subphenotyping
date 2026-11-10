# Aggregate diagnostics only are exported; all patient-specific chains remain private.
args<-commandArgs(trailingOnly=TRUE)
root<-normalizePath(args[1],mustWork=TRUE);batch<-args[2];source(args[3])
.libPaths(c(file.path(dirname(root),'R_libs_443'),.libPaths()))
suppressPackageStartupMessages(library(jsonlite));suppressPackageStartupMessages(library(posterior))
suppressPackageStartupMessages(library(coda));suppressPackageStartupMessages(library(digest))
plan<-fromJSON(file.path(root,'plans',batch,'batch_plan.json'),simplifyVector=FALSE)
tag<-if(length(args)>=4)args[4] else batch
out<-file.path(root,'analysis',tag);stopifnot(!dir.exists(out));dir.create(out,recursive=TRUE)
jwrite<-function(x,p)write_json(x,file.path(out,p),auto_unbox=TRUE,pretty=TRUE,digits=12,na='null')
completed<-list();failures<-list()
for(job in plan$jobs) {
  path<-file.path(root,'runs',job$name,'status.json')
  if(!file.exists(path)){failures[[job$name]]<-list(status='MISSING');next}
  s<-fromJSON(path,simplifyVector=TRUE)
  if(s$status!='COMPLETED_SAMPLING_NOT_CONVERGENCE_VERDICT'){failures[[job$name]]<-s;next}
  s$directory<-dirname(path);completed[[job$name]]<-s
}
keys<-vapply(completed,function(s)paste(s$cohort,s$scenario,s$K,sep='__'),character(1))
all_summary<-list();allpairs<-list();allinitpairs<-list();diag_tables<-list()
for(key in unique(keys)) {
  jobs<-completed[keys==key];jobs<-jobs[order(vapply(jobs,function(s)s$chain_index,numeric(1)))]
  n<-length(jobs);k<-jobs[[1]]$K
  assign<-lapply(jobs,function(s)read.csv(file.path(s$directory,'assignments.csv')))
  stopifnot(all(vapply(assign,function(a)identical(a$stay_id,assign[[1]]$stay_id),logical(1))))
  N<-nrow(assign[[1]])
  pp<-lapply(assign,function(a)best_alignment(assign[[1]]$group,a$group,k))
  pairA<-diag(1,n);pairM<-diag(1,n);initA<-diag(1,n)
  inits<-lapply(jobs,function(s)readRDS(file.path(s$directory,'initial_values.rds')))
  contracts<-lapply(jobs,function(s)fromJSON(file.path(s$directory,'input_contract.json')))
  stopifnot(length(unique(vapply(contracts,function(s)s$prior_b_sha256,character(1))))==1L,
            length(unique(vapply(contracts,function(s)s$prior_eps_sha256,character(1))))==1L,
            length(unique(vapply(contracts,function(s)s$input_sha256,character(1))))==1L)
  for(i in seq_len(n))if(i<n)for(j in (i+1):n) {
    a<-best_alignment(assign[[i]]$group,assign[[j]]$group,k)
    pairA[i,j]<-pairA[j,i]<-a$ARI;pairM[i,j]<-pairM[j,i]<-a$agreement
    allpairs[[length(allpairs)+1L]]<-data.frame(case=key,chain_a=jobs[[i]]$chain_index,
      chain_b=jobs[[j]]$chain_index,ARI=a$ARI,matched_agreement=a$agreement)
    initA[i,j]<-initA[j,i]<-adjusted_rand(inits[[i]]$init.b$r,inits[[j]]$init.b$r)
    allinitpairs[[length(allinitpairs)+1L]]<-data.frame(case=key,chain_a=jobs[[i]]$chain_index,
      chain_b=jobs[[j]]$chain_index,initial_ARI=initA[i,j],
      initial_values_differ=!identical(inits[[i]]$init.b,inits[[j]]$init.b))
  }
  # Complete-link grouping: every pair in a proposed local solution meets both criteria.
  groups<-lapply(seq_len(n),function(i)i)
  repeat {
    candidates<-list()
    if(length(groups)>1)for(i in 1:(length(groups)-1))for(j in (i+1):length(groups)) {
      g<-c(groups[[i]],groups[[j]])
      if(min(pairA[g,g])>=.90 && min(pairM[g,g])>=.95)
        candidates[[length(candidates)+1L]]<-list(i=i,j=j,score=min(pairA[g,g]))
    }
    if(!length(candidates))break
    h<-candidates[[which.max(vapply(candidates,function(x)x$score,numeric(1)))]]
    groups[[h$i]]<-c(groups[[h$i]],groups[[h$j]]);groups<-groups[-h$j]
  }
  raw_pars<-lapply(jobs,function(j)readRDS(file.path(j$directory,'parameter_chains.rds')))
  pars<-lapply(seq_along(jobs),function(i)align_parameter_chain(raw_pars[[i]],pp[[i]]$map,k))
  sets<-c(list(all_chains=seq_len(n)),setNames(groups,paste0('local_solution_',seq_along(groups))))
  mode_summaries<-list();traj<-list()
  for(set_name in names(sets)) {
    indices<-sets[[set_name]]
    local_pp<-local_alignment(assign,indices,k)
    setpars<-lapply(seq_along(indices),function(i)align_parameter_chain(raw_pars[[indices[i]]],local_pp[[i]]$map,k))
    valid_length<-min(vapply(setpars,function(p)nrow(p$means),numeric(1)))
    rows<-list()
    if(length(indices)>=4) {
      for(pname in names(setpars[[1]])) {
        nc<-ncol(setpars[[1]][[pname]])
        for(col in seq_len(nc)) {
          m<-vapply(setpars,function(p)p[[pname]][seq_len(valid_length),col],numeric(valid_length))
          v<-chain_diagnostics(m)
          rows[[length(rows)+1L]]<-data.frame(case=key,set=set_name,parameter=paste(pname,col,sep=':'),
            chains=length(indices),draws=valid_length,rhat=v[1],bulk_ESS=v[2],tail_ESS=v[3],MCSE_mean=v[4],
            exact_constant=length(unique(as.numeric(m)))==1L)
        }
      }
    }
    tab<-if(length(rows))do.call(rbind,rows) else NULL
    if(!is.null(tab))diag_tables[[length(diag_tables)+1L]]<-tab
    pass<-!is.null(tab) && all(is.finite(tab$rhat)&tab$rhat<=1.01&tab$bulk_ESS>=400&tab$tail_ESS>=400)
    dmat<-vapply(setpars,function(p)as.numeric(p$deviance)[seq_len(valid_length)],numeric(valid_length))
    mode_summaries[[set_name]]<-list(chains=vapply(jobs[indices],function(s)s$chain_index,numeric(1)),
      alignment_reference_chain=jobs[[indices[1]]]$chain_index,
      alignment_optimal_permutations=vapply(local_pp,function(p)p$optimal_permutations,numeric(1)),
      alignment_gap_to_next_distinct=vapply(local_pp,function(p)p$gap_to_next_distinct,numeric(1)),
      enough_chains=length(indices)>=4,global_parameter_diagnostics_pass=pass,
      maximum_rhat=if(is.null(tab))NULL else max(tab$rhat,na.rm=TRUE),
      minimum_bulk_ESS=if(is.null(tab))NULL else min(tab$bulk_ESS,na.rm=TRUE),
      minimum_tail_ESS=if(is.null(tab))NULL else min(tab$tail_ESS,na.rm=TRUE),
      noncomputable_parameters=if(is.null(tab))NULL else sum(!is.finite(tab$rhat)),
      mean_deviance=mean(dmat),deviance_mcse=posterior::mcse_mean(dmat),
      minimum_pairwise_ARI=min(pairA[indices,indices]),minimum_matched_agreement=min(pairM[indices,indices]),
      single_chain_Geweke_flag_fractions=vapply(jobs[indices],function(s)s$geweke_flag_fraction,numeric(1)))
    feature<-jobs[[1]]$features;points<-c(-2,-1,1,8,12,20,28)
    for(a in seq_along(indices))for(j in seq_len(k))for(v in seq_along(feature))for(t in points) {
      d<-2*length(feature);idx<-(j-1)*d+2*v-1
      draw<-setpars[[a]]$means[,idx]+t*setpars[[a]]$means[,idx+1]
      qs<-quantile(draw,c(.025,.5,.975),names=FALSE)
      traj[[length(traj)+1L]]<-data.frame(case=key,set=set_name,reference_chain=jobs[[indices[1]]]$chain_index,
        chain=jobs[[indices[a]]]$chain_index,component=j,response=feature[v],window=t,
        mean=mean(draw),q025=qs[1],median=qs[2],q975=qs[3])
    }
    rm(setpars)
  }
  # In addition to all population covariance elements, report near-boundary correlations and condition numbers.
  covstats<-lapply(seq_along(pars),function(i) {
    p<-pars[[i]];d<-ncol(p$means)/k;lt<-d*(d+1)/2
    cond<-numeric(nrow(p$covariance)*k);min_eigen<-cond;counter<-0L
    for(m in seq_len(nrow(p$covariance)))for(j in seq_len(k)) {
      cv<-unpack_covariance(p$covariance[m,((j-1)*lt+1):(j*lt)],d)
      rho<-cov2cor(cv);ev<-eigen(rho,symmetric=TRUE,only.values=TRUE)$values
      counter<-counter+1L;cond[counter]<-max(ev)/min(ev);min_eigen[counter]<-min(ev)
    }
    list(chain=jobs[[i]]$chain_index,correlation_abs_gt_095_fraction=mean(abs(p$cor)>.95),
      correlation_condition_number_gt_1e8_fraction=mean(cond>1e8),maximum_correlation_condition_number=max(cond),
      minimum_correlation_eigenvalue=min(min_eigen))
  })
  # Each trajectory table explicitly identifies its local/global reference.
  write.csv(do.call(rbind,traj),file.path(out,paste0(key,'__trajectory_parameters.csv')),row.names=FALSE)
  all_summary[[key]]<-list(cohort=jobs[[1]]$cohort,scenario=jobs[[1]]$scenario,K=k,admissions=N,
    successful_chains=n,expected_chains=if(plan$mode %in% c('base','extended','cv_base'))8L else 4L,
    profile=jobs[[1]]$profile,solution_groups=lapply(groups,function(g)vapply(jobs[g],function(s)s$chain_index,numeric(1))),
    solution_chain_frequency_is_posterior_probability=FALSE,
    minimum_initial_ARI=if(n>1)min(initA[lower.tri(initA)]) else NULL,
    minimum_final_ARI=if(n>1)min(pairA[lower.tri(pairA)]) else NULL,
    minimum_final_matched_agreement=if(n>1)min(pairM[lower.tri(pairM)]) else NULL,
    class_sizes=lapply(jobs,function(s)list(chain=s$chain_index,sizes=s$final_class_sizes)),
    any_class_below_3percent=any(vapply(jobs,function(s)min(s$final_class_sizes)/N<.03,logical(1))),
    mean_deviances=vapply(jobs,function(s)s$mean_deviance,numeric(1)),
    diagnostics=mode_summaries,covariance_boundary_diagnostics=covstats,
    interpretation=if(plan$mode=='pilot')'Pilot only; does not establish convergence or select K.' else 'Requires mode competition, patient probability diagnostics and score validation before a final claim.',
    fully_resolves_reviewer_comment=FALSE)
  rm(pars,raw_pars,inits);gc()
  jwrite(all_summary,'summary.json')
}
if(length(allpairs))write.csv(do.call(rbind,allpairs),file.path(out,'pairwise_membership.csv'),row.names=FALSE)
if(length(allinitpairs))write.csv(do.call(rbind,allinitpairs),file.path(out,'initialization_pairwise.csv'),row.names=FALSE)
if(length(diag_tables))write.csv(do.call(rbind,diag_tables),file.path(out,'population_diagnostics.csv'),row.names=FALSE)
jwrite(failures,'failures.json')
jwrite(list(batch=batch,mode=plan$mode,cases=length(all_summary),successful_jobs=length(completed),
  analysis_tag=tag,local_alignment_reference='first successful chain within each local solution',
  failed_or_missing_jobs=length(failures),analysis_complete=TRUE,final_scientific_acceptance=FALSE,
  plan_sha256=digest(file=file.path(root,'plans',batch,'batch_plan.json'),algo='sha256')),'analysis_receipt.json')
cat(toJSON(list(batch=batch,cases=length(all_summary),successful_jobs=length(completed),failures=length(failures)),auto_unbox=TRUE),'\n')
