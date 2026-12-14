ldh_sensitivity <- function() {
  endpoint<-rd('endpoint_ledger');out<-list()
  for(t in active_tracks){
    d<-get(t,envir=environment(ldh_sensitivity));e<-endpoint[match(d$Observation_ID,endpoint$Observation_ID),];stopifnot(identical(d$Observation_ID,e$Observation_ID))
    variants<-list(All=d,Primary_endpoint=d[d$Secondary_endpoint==0,],Search_cutoff=d[d$Cutoff_hold==0,],Documented_operation=d[!e$Endpoint_operation%in%c('Unknown','Multiple procedures documented; target not resolved','Total soil burden'),],Documented_IE_path=d[e$IE_path!='Unknown',])
    if(t=='A'){
      variants$Traceable_variance<-d[d$Variance_source=='Recovered_from_reported_statistics',]
      variants$Constant_working_variance<-d;variants$Constant_working_variance$v<-median(d$v)
    }
    if(t!='B')variants$Exclude_vi_below_1e_6<-d[d$v>=1e-6,]
    if(t=='C'){
      variants$Mean_CV<-d;variants$Mean_CV$v<-d$CV_mean_v2
      variants$Trimmed_CV<-d;variants$Trimmed_CV$v<-d$CV_trim_v2
    }
    for(n in names(variants)){
      z<-variants[[n]]
      if(t!='B')z<-z[is.finite(z$v)&z$v>0,]
      out[[length(out)+1L]]<-cbind(Scenario=n,intercept(z,t,'Overall')$result)
    }
  }
  wr(bind(out),'sensitivity_overall')
}
