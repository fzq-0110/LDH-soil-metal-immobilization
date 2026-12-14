ldh_influence <- function() {
  all<-summaries<-stress<-list()
  for(t in intersect(active_tracks,c('A','C')))for(g in c('Overall','Medium_2.M3')){
    path<-if(g=='Overall')ldh_model_path(t,g)else file.path(root,'models',paste(t,g,'rds',sep='.'))
    if(!file.exists(path))stop('Run meta and moderators before influence diagnostics.')
    d<-if(g=='Overall')get(t,envir=environment(ldh_influence))else ldh_members(t,'Medium_2','M3');m<-readRDS(path)
    stopifnot(identical(as.character(m$slab),d$Observation_ID))
    X<-m$X;V<-m$vb;y<-as.numeric(m$yi);b<-1/(d$v+m$sigma2[2]);bsum<-ave(b,d$Article_ID,FUN=sum);bb<-m$sigma2[1]/(1+m$sigma2[1]*bsum)
    applyW<-function(z){z<-as.matrix(z);s<-apply(z*b,2,function(x)ave(x,d$Article_ID,FUN=sum));z*b-s*(bb*b)}
    WX<-applyW(X);resid<-y-c(X%*%m$beta);WR<-c(applyW(resid));wd<-b-bb*b^2
    hat<-rowSums((X%*%V)*WX);rv<-d$v+sum(m$sigma2)-rowSums((X%*%V)*X);z<-resid/sqrt(pmax(0,rv))
    qvq<-rowSums((WX%*%V)*WX);delta<-sweep(WX%*%V,1,WR/(wd-qvq),'*');cook<-rowSums((delta%*%solve(V))*delta)
    k<-nrow(d);p<-ncol(X)
    a<-data.frame(Track=t,Model=g,Observation_ID=d$Observation_ID,Article_ID=d$Article_ID,Hat=hat,Standardized_residual=z,Cook_fixed_components=cook,Hat_flag=hat>2*p/k,Residual_flag=abs(z)>3,Cook_flag=cook>4/k)
    all[[length(all)+1L]]<-a
    summaries[[length(summaries)+1L]]<-data.frame(Track=t,Model=g,k=k,p=p,Article_n=nar(d),Hat_flags=sum(a$Hat_flag),Residual_flags=sum(a$Residual_flag),Cook_flags=sum(a$Cook_flag))
    j<-if(g=='Overall')1L else match('FocalSoil',colnames(X))
    for(flag in c('Residual_flag','Cook_flag')){
      keep<-!a[[flag]];f<-capture_fit(d[keep,],X[keep,,drop=FALSE]);s<-if(is.null(f$m))rep(NA_real_,3)else c(coef(f$m)[j],f$m$ci.lb[j],f$m$ci.ub[j])
      stress[[length(stress)+1L]]<-data.frame(Track=t,Model=g,Scenario=flag,k=sum(keep),Article_n=nar(d[keep,]),Removed=sum(!keep),IE=s[1],CI_low=s[2],CI_high=s[3],Status=f$status)
    }
  }
  wr(bind(all),'influence_diagnostics');wr(bind(summaries),'influence_counts');wr(bind(stress),'influence_omission_sensitivity')
  # All flags remain diagnostic; no input or primary-analysis row is deleted.
}
