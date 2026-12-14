ldh_independence_sensitivity <- function(leave_one_observation=FALSE) {
  pools<-bias<-trim<-loo<-list()
  for(t in active_tracks)for(g in c('Overall','Soil','Non-soil','As','Cd','Pb')){
    d<-groups(get(t,envir=environment(ldh_independence_sensitivity)))[[g]];k<-nrow(d)
    if(t=='B'){
      e<-mean(d$RR);se<-sd(d$RR)/sqrt(k);q<-qt(.975,k-1)
      pools[[length(pools)+1L]]<-data.frame(Track=t,Group=g,k=k,Article_n=nar(d),IE=e,CI_low=e-q*se,CI_high=e+q*se,Method='Observation-equal mean and Student-t CI; independence sensitivity')
      next
    }
    d$Variance<-d$v
    f<-tryCatch(rma.uni(RR,vi=v,data=d,method='REML'),error=function(e)NULL)
    if(is.null(f))f<-tryCatch(rma.uni(RR,vi=v,data=d,method='REML',control=list(stepadj=.5,maxiter=1000)),error=function(e)NULL)
    if(is.null(f)){
      pools[[length(pools)+1L]]<-data.frame(Track=t,Group=g,k=k,Article_n=nar(d),IE=NA_real_,CI_low=NA_real_,CI_high=NA_real_,Method='Single-level REML did not converge')
      next
    }
    pools[[length(pools)+1L]]<-data.frame(Track=t,Group=g,k=k,Article_n=nar(d),IE=as.numeric(coef(f)),CI_low=f$ci.lb,CI_high=f$ci.ub,Method='Single-level rma.uni REML; observation independence assumption')
    if(k>=10&&nar(d)>=2&&length(unique(d$v))>=3){
      # Archived large-cohort engine: the same one-component REML likelihood.
      p<-if(k>160)tryCatch(profile_regression(d$RR,d$v,cbind(1,sqrt(d$v))),error=function(e)NULL)else NULL
      eg<-if(k<=160)tryCatch(regtest(f,model='rma',predictor='sei',ret.fit=TRUE),error=function(e)NULL)else if(!is.null(p))list(zval=p$b[2]/p$se[2],pval=2*pnorm(-abs(p$b[2]/p$se[2])))else NULL
      if(!is.null(eg)){
        bias[[length(bias)+1L]]<-data.frame(Track=t,Group=g,k=k,z=eg$zval,p=eg$pval,Status='Exploratory observation-level small-study diagnostic')
        side<-if(eg$zval<0)'right'else'left'
        tf<-if(k<=160)tryCatch(trimfill(f,estimator='L0'),error=function(e)NULL)else tryCatch(profile_trimfill(d,list(b=as.numeric(coef(f)),se=f$se),side),error=function(e)NULL)
        if(!is.null(tf))trim[[length(trim)+1L]]<-data.frame(Track=t,Group=g,k=k,Estimated_missing_effects=tf$k0,IE=as.numeric(tf$b)[1],CI_low=tf$ci.lb[1],CI_high=tf$ci.ub[1],Status='Exploratory; imputed points are not publications')
        else trim[[length(trim)+1L]]<-data.frame(Track=t,Group=g,k=k,Estimated_missing_effects=NA_real_,IE=NA_real_,CI_low=NA_real_,CI_high=NA_real_,Status='Trim-and-fill unavailable or did not converge')
      }
    }
    if(leave_one_observation&&t=='A'&&g=='Overall'){
      for(i in seq_len(k)){
        ff<-tryCatch(rma.uni(RR,vi=v,data=d[-i,],method='REML'),error=function(e)NULL)
        loo[[length(loo)+1L]]<-data.frame(Observation_removed=d$Observation_ID[i],IE=if(is.null(ff))NA_real_ else as.numeric(coef(ff)),CI_low=if(is.null(ff))NA_real_ else ff$ci.lb,CI_high=if(is.null(ff))NA_real_ else ff$ci.ub,Model='Single-level REML, not the primary multilevel model')
      }
    }
  }
  wr(bind(pools),'observation_independence_pooled');wr(bind(bias),'observation_independence_egger');wr(bind(trim),'observation_independence_trimfill')
  if(length(loo))wr(bind(loo),'leave_one_observation_out')
}
