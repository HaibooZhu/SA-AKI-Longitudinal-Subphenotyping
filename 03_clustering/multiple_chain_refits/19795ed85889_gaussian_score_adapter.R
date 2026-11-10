make_sufficient_statistics <- function(df,features) {
  ids<-sort(unique(df$stay_id));groups<-split(seq_len(nrow(df)),factor(df$stay_id,levels=ids))
  t(vapply(groups,function(ix)unlist(lapply(features,function(f){
    keep<-ix[!is.na(df[[f]][ix])];t<-df$time[keep];y<-df[[f]][keep]
    c(length(keep),sum(t),sum(t*t),sum(y),sum(t*y),sum(y*y))
  })),numeric(length(features)*6)))
}
exact_score_model <- function(fit,df,features,draws=seq_len(nrow(fit$mu_b)),keep_subject_draws=FALSE,
                              keep_component_draws=FALSE,relabel=FALSE) {
  gaussian_marginal_score_cpp(make_sufficient_statistics(df,features),
    mixAK::NMixChainComp(fit,relabel=relabel,param='w_b')[draws,,drop=FALSE],
    mixAK::NMixChainComp(fit,relabel=relabel,param='mu_b')[draws,,drop=FALSE],
    mixAK::NMixChainComp(fit,relabel=relabel,param='Sigma_b')[draws,,drop=FALSE],
    fit$sigma_eps[draws,,drop=FALSE],keep_subject_draws,keep_component_draws)
}
