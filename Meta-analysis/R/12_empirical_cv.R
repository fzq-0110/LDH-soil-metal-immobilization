ldh_empirical_cv <- function() {
  # Reuse the frozen calibration donor pool that generated the archived CV extension.
  # Do not recalibrate on a later dataset or assign variance to new observations.
  donors<-rd('cv_donors');targets<-C[C$C_source_v2=='Empirical_CV_Estimated',]
  estimate<-function(target,pool){
    pool<-pool[pool$Article_ID!=target$Article_ID,]
    specs<-list(c('Metal','Medium','Endpoint_family'),c('Metal','Medium'),c('Medium','Endpoint_family'),'Medium')
    for(fields in specs){
      if('Endpoint_family'%in%fields&&target$Endpoint_family=='Unknown')next
      z<-pool
      for(k in fields)z<-z[z[[k]]==as.character(target[[k]]),]
      if(nar(z)<3)next
      ar<-aggregate(cbind(CV_ck,CV_t)~Article_ID,z,median)
      return(c(CV_ck=median(ar$CV_ck),CV_t=median(ar$CV_t),Donor_articles=nar(z),Donor_rows=nrow(z)))
    }
    c(CV_ck=NA,CV_t=NA,Donor_articles=0,Donor_rows=0)
  }
  out<-list()
  for(i in seq_len(nrow(targets))){
    a<-targets[i,];cv<-estimate(a,donors)
    v<-(cv['CV_t']*a$T_used)^2/(a$n_t*a$CK_used^2)+a$T_used^2*(cv['CV_ck']*a$CK_used)^2/(a$n_ck*a$CK_used^4)
    out[[i]]<-data.frame(Observation_ID=a$Observation_ID,Article_ID=a$Article_ID,cv_ck=cv['CV_ck'],cv_t=cv['CV_t'],Donor_articles=cv['Donor_articles'],Donor_rows=cv['Donor_rows'],vi_from_frozen_calibration=unname(v),Frozen_assigned_vi=a$vi_Cv2,Use='Sensitivity only; uncertainty conditional on assigned variance',row.names=NULL)
  }
  wr(bind(out),'empirical_cv_calibration')
}
