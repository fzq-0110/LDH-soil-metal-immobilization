ldh_model_selection <- function() {
  d<-rd('model_comparison_1265');stopifnot(nrow(d)==1265,all(d$vi>0),!anyDuplicated(d$Observation_ID))
  rows<-list()
  for(g in unique(d$Stratum))for(j in 1:4) {
    z<-d[d$Stratum==g,];z$Article<-factor(z$Article_ID);z$Obs<-z$Observation_ID
    method<-if(j<=2)'ML'else'REML';nested<-j%%2==0;warn<-character();err<-''
    # Exact archived default optimizer; failed fits remain reported failures.
    m<-withCallingHandlers(tryCatch(rma.mv(RR,vi,random=if(nested)~1|Article/Obs else ~1|Article,data=z,method=method,slab=Obs,sparse=TRUE),error=function(e){err<<-conditionMessage(e);NULL}),warning=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart('muffleWarning')} )
    v<-rep(NA_real_,9);names(v)<-c('IE','SE','CI_low','CI_high','Tau_source','Tau_observation','logLik','AIC','BIC')
    if(!is.null(m)){v<-c(as.numeric(coef(m)),m$se,m$ci.lb,m$ci.ub,m$sigma2[1],if(nested)m$sigma2[2]else NA,as.numeric(logLik(m)),AIC(m),BIC(m));names(v)<-c('IE','SE','CI_low','CI_high','Tau_source','Tau_observation','logLik','AIC','BIC')}
    rows[[length(rows)+1L]]<-cbind(data.frame(Stratum=g,Model=paste0('M',j),Method=method,Structure=if(nested)'Article/Observation'else'Article',k=nrow(z),Article_n=nar(z),Status=if(is.null(m))'Failed'else'Converged',Warnings=paste(unique(warn),collapse=' | '),Error=err),as.data.frame(as.list(v)))
  }
  z<-bind(rows);wr(z,'model_structure_comparison')
  wr(data.frame(Note=c('Compare AIC/BIC within the same estimation method and same cohort.','No ordinary chi-square LRT p is assigned to a zero-boundary variance component.','M1-M4 here denote estimation/random structure, not moderator adjustment levels.')),'model_structure_notes')
}
