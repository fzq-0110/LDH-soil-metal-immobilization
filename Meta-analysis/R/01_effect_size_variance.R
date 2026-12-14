# RR and IE denote the same proportional effect. No log-response ratio is used.
ie_residual <- function(ck,t)ifelse(is.finite(ck)&ck>0&is.finite(t),1-t/ck,NA_real_)
ie_variance_se <- function(ck,t,se_ck,se_t,cov_ck_t=0) {
  ok<-is.finite(ck)&ck>0&is.finite(t)&is.finite(se_ck)&se_ck>=0&is.finite(se_t)&se_t>=0&is.finite(cov_ck_t)
  v<-se_t^2/ck^2+t^2*se_ck^2/ck^4-2*t*cov_ck_t/ck^3
  ifelse(ok,v,NA_real_) # Preserve any zero/negative result for review.
}
ie_variance_sd <- function(ck,t,sd_ck,sd_t,n_ck,n_t,cov_ck_t=0) {
  ok<-is.finite(n_ck)&n_ck>0&is.finite(n_t)&n_t>0
  ifelse(ok,ie_variance_se(ck,t,sd_ck/sqrt(n_ck),sd_t/sqrt(n_t),cov_ck_t),NA_real_)
}
capacity_to_residual <- function(c0,blank_amount,capacity,loading,loading_already_applied=FALSE) {
  # All terms must first be expressed on one documented common mass basis.
  # This utility never infers c0, dosage units, or their uncertainty.
  total<-if(loading_already_applied)capacity else capacity*loading
  list(ck=c0-blank_amount,t=c0-total)
}
ie_reported_se_variance <- function(se,percent_scale=FALSE) ifelse(is.finite(se)&se>=0,(if(percent_scale)se/100 else se)^2,NA_real_)
ldh_qc <- function() {
  d<-snapshot
  d$RR_arithmetic<-ie_residual(d$CK_used,d$T_used)
  d$vi_arithmetic_independent<-ie_variance_sd(d$CK_used,d$T_used,d$CK_SD_verified,d$T_SD_verified,d$n_ck,d$n_t)
  d$RR_difference<-d$RR_arithmetic-d$RR
  d$vi_relative_difference<-(d$vi_arithmetic_independent-d$vi_observed)/abs(d$vi_observed)
  d$Variance_numeric_status<-ifelse(is.na(d$vi_observed),'Missing',ifelse(d$vi_observed==0,'Zero',ifelse(d$vi_observed<0,'Negative','Positive')))
  d$Arithmetic_note<-'Arithmetic diagnostic only; frozen verified effect/variance and eligibility are not overwritten.'
  d$Covariance_note<-ifelse(is.na(d$Dependence),'Dependence not resolved',d$Dependence)
  wr(d[c('Observation_ID','Article_ID','RR','vi_observed','RR_arithmetic','vi_arithmetic_independent','RR_difference','vi_relative_difference','Variance_numeric_status','Variance_source','Shared_CK_ID','Time_cluster','Arithmetic_note','Covariance_note')],'effect_size_variance_audit')
  flow<-data.frame(Stage=c('Harmonized reviewed snapshot','Complete numerical IE: B','Positive observed-variance primary: A','Observed plus frozen empirical-CV sensitivity: C'),k=c(nrow(snapshot),nrow(B),nrow(A),nrow(C)),Article_n=c(nar(snapshot),nar(B),nar(A),nar(C)))
  wr(flow,'dataset_flow')
  counts<-bind(lapply(c('A','B','C'),function(t){d<-get(t,envir=environment(ldh_qc));bind(lapply(split(d,list(d$Metal,d$Medium_3),drop=TRUE),function(z)data.frame(Track=t,Metal=z$Metal[1],Medium=z$Medium_3[1],k=nrow(z),Article_n=nar(z))))}))
  wr(counts,'dataset_metal_medium_counts')
}
