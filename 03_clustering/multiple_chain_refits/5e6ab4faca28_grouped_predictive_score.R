# Admissions of the same held-out patient share the parameter draw. Sum their
# log likelihoods before averaging draws; never sum admission-wise log means.
log_mean_exp <- function(x) {
  stopifnot(length(x)>0L,all(is.finite(x)))
  hi<-max(x);hi+log(mean(exp(x-hi)))
}
group_patient_predictive <- function(stay_loglik,stay_ids,patient_map) {
  stopifnot(is.matrix(stay_loglik),nrow(stay_loglik)==length(stay_ids),
    !anyDuplicated(stay_ids),!anyDuplicated(patient_map$stay_id),
    setequal(stay_ids,patient_map$stay_id),!anyNA(patient_map$patient_id),
    all(is.finite(stay_loglik)))
  patient<-as.character(patient_map$patient_id[match(stay_ids,patient_map$stay_id)])
  grouped<-rowsum(stay_loglik,group=patient,reorder=TRUE)
  list(patient_order=rownames(grouped),loglik=grouped,
       log_predictive=apply(grouped,1,log_mean_exp),
       draws=ncol(grouped),admissions=nrow(stay_loglik),patients=nrow(grouped))
}
