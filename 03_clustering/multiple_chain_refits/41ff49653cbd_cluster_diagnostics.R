# Shared, outcome-blind comparison and exact Gaussian marginal verification.
permutations_k <- function(k) {
  if(k==1L)return(matrix(1L,1,1))
  do.call(rbind,lapply(seq_len(k),function(j){
    sub<-permutations_k(k-1L);cbind(j,matrix(setdiff(seq_len(k),j)[sub],nrow(sub)))
  }))
}
adjusted_rand <- function(a,b) {
  stopifnot(length(a)==length(b),length(a)>=2,!anyNA(a),!anyNA(b))
  tab<-table(a,b);choose2<-function(x)x*(x-1)/2
  n<-choose2(sum(tab));aa<-sum(choose2(rowSums(tab)));bb<-sum(choose2(colSums(tab)))
  expected<-aa*bb/n;denom<-(aa+bb)/2-expected
  if(abs(denom)<1e-12)return(if(identical(outer(a,a,'=='),outer(b,b,'==')))1 else 0)
  (sum(choose2(tab))-expected)/denom
}
best_alignment <- function(reference,other,k) {
  pp<-permutations_k(k)
  scores<-apply(pp,1,function(p)mean(reference==p[other]))
  p<-as.integer(pp[which.max(scores),])
  distinct<-sort(unique(scores),decreasing=TRUE)
  list(map=p,agreement=max(scores),ARI=adjusted_rand(reference,other),
       optimal_permutations=sum(abs(scores-max(scores))<1e-12),
       gap_to_next_distinct=if(length(distinct)>1)distinct[1]-distinct[2] else 0)
}
align_parameter_chain <- function(z,map,k) {
  stopifnot(identical(sort(as.integer(map)),seq_len(k)))
  for(name in intersect(c('weights','means','sd','cor','covariance'),names(z))) {
    width<-ncol(z[[name]])/k;stopifnot(width==as.integer(width))
    ord<-match(seq_len(k),map)
    cols<-unlist(lapply(ord,function(h)seq.int((h-1)*width+1,h*width)))
    z[[name]]<-z[[name]][,cols,drop=FALSE]
  }
  z
}
local_alignment <- function(assignments,indices,k) {
  stopifnot(length(indices)>0)
  lapply(indices,function(i)best_alignment(assignments[[indices[1]]]$group,assignments[[i]]$group,k))
}
chain_diagnostics <- function(mat) {
  stopifnot(is.matrix(mat),all(is.finite(mat)))
  c(rhat=posterior::rhat(mat),bulk_ESS=posterior::ess_bulk(mat),tail_ESS=posterior::ess_tail(mat),
    MCSE_mean=posterior::mcse_mean(mat))
}
unpack_covariance <- function(packed,d) {
  z<-matrix(0,d,d);z[lower.tri(z,diag=TRUE)]<-packed
  z+t(z)-diag(diag(z),d)
}
log_sum_exp <- function(z) {a<-max(z);a+log(sum(exp(z-a)))}
gaussian_subject_draw <- function(y,z,weights,means,covs,residual_var) {
  # Dense, direct MVN reference; no fitted patient random effect is used.
  good<-!is.na(y);y<-y[good];z<-z[good,,drop=FALSE];noise<-residual_var[good]
  if(!length(y))return(0)
  stopifnot(all(is.finite(y)),all(is.finite(z)),all(noise>0),abs(sum(weights)-1)<1e-8)
  logs<-vapply(seq_along(weights),function(k) {
    if(weights[k]<=0)return(-Inf)
    V<-z%*%covs[[k]]%*%t(z)+diag(noise,length(noise))
    L<-chol(V);r<-forwardsolve(t(L),as.numeric(y-z%*%means[k,]))
    log(weights[k])-.5*(length(y)*log(2*pi)+2*sum(log(diag(L)))+sum(r*r))
  },numeric(1))
  log_sum_exp(logs)
}
exact_gaussian_deviance <- function(fit,df,features,draws) {
  d<-fit$dimb;k<-fit$prior.b$Kmax;nr<-length(features);lt<-d*(d+1)/2
  mu<-mixAK::NMixChainComp(fit,relabel=FALSE,param='mu_b')
  cov<-mixAK::NMixChainComp(fit,relabel=FALSE,param='Sigma_b')
  groups<-split(seq_len(nrow(df)),factor(df$stay_id,levels=sort(unique(df$stay_id))))
  designs<-lapply(groups,function(ix){
    nn<-length(ix);y<-as.numeric(as.matrix(df[ix,features,drop=FALSE]));z<-matrix(0,nn*nr,d)
    for(j in seq_len(nr)){r<-((j-1)*nn+1):(j*nn);z[r,(2*j-1):(2*j)]<-cbind(1,df$time[ix])}
    list(y=y,z=z,response=rep(seq_len(nr),each=nn))
  })
  vapply(draws,function(m){
    means<-matrix(mu[m,],nrow=k,byrow=TRUE)
    covs<-lapply(seq_len(k),function(j)unpack_covariance(cov[m,((j-1)*lt+1):(j*lt)],d))
    -2*sum(vapply(designs,function(p)gaussian_subject_draw(p$y,p$z,fit$w_b[m,],means,covs,
      fit$sigma_eps[m,p$response]^2),numeric(1)))
  },numeric(1))
}
ped_pair <- function(a,b,seed=2026101825L) {
  # Exact argument mapping from installed mixAK 5.8 GLMM_MCMC PED block.
  stopifnot(a$lalpha==0,b$lalpha==0,all(a$dist=='gaussian'),all(b$dist=='gaussian'),
    identical(a$Cpar,b$Cpar),identical(a$scale.b,b$scale.b),identical(a$prior.b,b$prior.b),
    nrow(a$mu_b)==nrow(b$mu_b))
  cp<-a$R2_Cpar;M<-nrow(a$mu_b);set.seed(seed)
  res<-.C(mixAK:::C_GLMM_PED,PED=double(5),pm.indDevObs=double(cp$I),
    pm.indpopt=double(cp$I),pm.windpopt=double(cp$I),
    invalid.indDevObs=integer(cp$I),invalid.indpopt=integer(cp$I),invalid.windpopt=integer(cp$I),
    sum.ISweight=double(cp$I),chGLMMLogL1=double(M),chGLMMLogL2=double(M),
    chGLMMLogL_repl1_ch1=double(M),chGLMMLogL_repl1_ch2=double(M),
    chGLMMLogL_repl2_ch1=double(M),chGLMMLogL_repl2_ch2=double(M),err=integer(1),
    Y_c=as.double(cp$Y_c),Y_d=as.integer(cp$Y_d),R_cd_dist=as.integer(c(cp$R_cd,cp$dist)),
    I_n=as.integer(c(cp$I,cp$n)),X=as.double(cp$X),Z=as.double(cp$Z),
    p_fI_q_rI=as.integer(cp$p_fI_q_rI),distribution_b=as.integer(cp$priorInt_b['distribution']),
    shiftScale_b=as.double(c(a$scale.b$shift,a$scale.b$scale)),
    chsigma_eps1=as.double(t(a$sigma_eps)),chK_b1=as.integer(a$K_b),chw_b1=as.double(t(a$w_b)),
    chmu_b1=as.double(t(a$mu_b)),chLi_b1=as.double(t(a$Li_b)),chQ_b1=as.double(t(a$Q_b)),
    chdf_b1=as.double(0),chbeta1=as.double(0),bhat1=as.double(t(a$poster.mean.profile[,1:a$dimb,drop=FALSE])),
    chsigma_eps2=as.double(t(b$sigma_eps)),chK_b2=as.integer(b$K_b),chw_b2=as.double(t(b$w_b)),
    chmu_b2=as.double(t(b$mu_b)),chLi_b2=as.double(t(b$Li_b)),chQ_b2=as.double(t(b$Q_b)),
    chdf_b2=as.double(0),chbeta2=as.double(0),bhat2=as.double(t(b$poster.mean.profile[,1:b$dimb,drop=FALSE])),
    M=as.integer(M),Dens_ZERO=as.double(1e-300),EMin=as.double(-100),PACKAGE='mixAK')
  stopifnot(res$err==0L)
  names(res$PED)<-c('D.expect','popt','PED','wpopt','wPED')
  res
}
