ldh_leave_one_source_out <- function() {
  set.seed(20261119L);out<-list()
  for(t in active_tracks)for(g in if(t=='B')c('Overall','Medium_2.M3')else c('Overall','Soil','Non-soil','As','Cd','Pb','Medium_2.M3')){
    if(g=='Medium_2.M3'){
      d<-ldh_members(t,'Medium_2','M3');X<-model.matrix(~Focal+Metal+dose_adjust+time_log,d);j<-match('FocalSoil',colnames(X));path<-file.path(root,'models',paste(t,g,'rds',sep='.'))
    }else {d<-groups(get(t,envir=environment(ldh_leave_one_source_out)))[[g]];X<-matrix(1,nrow(d),1);j<-1L;path<-ldh_model_path(t,g)}
    baseline<-if(t=='B'){if(g=='Overall')mean(tapply(d$RR,d$Article_ID,mean))else ldh_cr1(d,X)$beta[j]}else{if(!file.exists(path))stop('Run meta and moderators first.');as.numeric(coef(readRDS(path)))[j]}
    for(id in unique(d$Article_ID)){
      keep<-d$Article_ID!=id;z<-d[keep,];xx<-X[keep,,drop=FALSE];v<-rep(NA_real_,3);status<-''
      if(t=='B'&&g=='Overall'){am<-tapply(z$RR,z$Article_ID,mean);bs<-replicate(2000,mean(sample(am,length(am),TRUE)));v<-c(mean(am),quantile(bs,c(.025,.975)));status<-'Source bootstrap'}
      else if(t=='B'){
        if(qr(xx)$rank==ncol(xx)){f<-ldh_cr1(z,xx);a<-ldh_infer(seq_along(f$beta)==j,f$beta,f$V,f$df);v<-a[c('IE','CI_low','CI_high')];status<-'Source-balanced CR1'}else status<-'Rank deficient'
      }else {
        f<-capture_fit(z,xx,min_articles=4L);status<-f$status
        if(!is.null(f$m))v<-c(coef(f$m)[j],f$m$ci.lb[j],f$m$ci.ub[j])
      }
      out[[length(out)+1L]]<-data.frame(Track=t,Group=g,Article_removed=id,k=nrow(z),Article_n=nar(z),Full_IE=baseline,IE=unname(v[1]),CI_low=unname(v[2]),CI_high=unname(v[3]),Change=unname(v[1])-baseline,Status=status)
    }
  }
  a<-bind(out);wr(a,'leave_one_source_out')
  sm<-bind(lapply(split(a,list(a$Track,a$Group),drop=TRUE),function(z){x<-z[is.finite(z$IE),];if(!nrow(x))return(NULL);j<-which.max(abs(x$Change));data.frame(Track=x$Track[1],Group=x$Group[1],Attempted=nrow(z),Successful=nrow(x),IE_min=min(x$IE),IE_max=max(x$IE),Largest_signed_change=x$Change[j],Article_max=x$Article_removed[j])}))
  wr(sm,'leave_one_source_summary')
}
