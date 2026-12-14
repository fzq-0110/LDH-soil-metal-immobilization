ldh_stratum_influence <- function() {
  # Historical 1,265-row M4 diagnostic cohort, separate from the 1,478-row primary meta-analysis.
  d<-rd('model_comparison_1265');out<-list()
  for(g in unique(d$Stratum)){
    z<-d[d$Stratum==g,];z$Article<-factor(z$Article_ID);z$Obs<-z$Observation_ID
    f<-rma.mv(RR,vi,random=~1|Article/Obs,data=z,method='REML',slab=Obs,sparse=TRUE)
    k<-nrow(z);h<-as.numeric(hatvalues(f));r<-rstandard(f)$z
    c<-as.numeric(cooks.distance(f,reestimate=TRUE))
    out[[length(out)+1L]]<-data.frame(Stratum=g,Observation_ID=z$Observation_ID,Article_ID=z$Article_ID,Hat=h,Standardized_residual=r,Cook_reestimated=c,Hat_flag=h>2*f$p/k,Residual_flag=abs(r)>3,Cook_flag=c>4/k)
  }
  wr(bind(out),'stratum_influence_reestimated')
}
