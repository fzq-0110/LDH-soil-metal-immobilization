ldh_joint_contrasts <- function() {
  models<-rd('moderator_models','results');membership<-rd('model_membership','results');out<-pairs<-medium<-list()
  for(i in seq_len(nrow(models))) {
    r<-models[i,];if(!is.finite(r$p))next
    cfg<-config[config$Factor==r$Factor,];if(!nrow(cfg)||cfg$Type!='cat')next
    t<-r$Track;d<-get(t,envir=environment(ldh_joint_contrasts));d<-ldh_focal_data(d,r$Factor)
    mm<-membership[membership$Track==t&membership$Factor==r$Factor&membership$Model==r$Model,]
    if(!nrow(mm))next
    d<-droplevels(d[match(mm$Observation_ID,d$Observation_ID),]);stopifnot(identical(d$Observation_ID,mm$Observation_ID))
    terms<-strsplit(r$Formula,' + ',fixed=TRUE)[[1]];form<-reformulate(terms);X<-model.matrix(form,d)
    if(t=='B'){f<-ldh_cr1(d,X);b<-f$beta;V<-f$V;df<-f$df}
    else {
      p<-file.path(root,'models',paste(t,r$Factor,r$Model,'rds',sep='.'))
      m<-if(file.exists(p))readRDS(p)else capture_fit(d,X)$m
      if(is.null(m))next
      stopifnot(identical(as.character(m$slab),d$Observation_ID));b<-as.numeric(coef(m));V<-m$vb;df<-Inf
    }
    w<-1/as.numeric(table(d$Article_ID))[match(d$Article_ID,names(table(d$Article_ID)))];w<-w/sum(w);lev<-levels(d$Focal);LL<-list()
    for(g in lev){dd<-d;dd$Focal<-factor(g,levels=lev);L<-colSums(model.matrix(form,dd)*w);LL[[g]]<-L;z<-d[d$Focal==g,];q<-ldh_infer(L,b,V,df);out[[length(out)+1L]]<-cbind(data.frame(Track=t,Factor=r$Factor,Model=r$Model,Category=g,k=nrow(z),Article_n=nar(z),Model_k=nrow(d),Model_Article_n=nar(d)),as.data.frame(as.list(q)))}
    if(length(lev)>1)for(v in combn(lev,2,simplify=FALSE)){
      if(r$Factor%in%c('Medium_2','SYDX'))v<-rev(v)
      q<-ldh_infer(LL[[v[1]]]-LL[[v[2]]],b,V,df)
      pairs[[length(pairs)+1L]]<-cbind(data.frame(Track=t,Factor=r$Factor,Model=r$Model,Category_A=v[1],Category_B=v[2],k=nrow(d),Article_n=nar(d)),as.data.frame(as.list(q)))
    }
    if(r$Factor=='Medium_2'){
      j<-match('FocalSoil',colnames(X));q<-ldh_infer(seq_along(b)==j,b,V,df)
      medium[[length(medium)+1L]]<-cbind(data.frame(Track=t,Model=r$Model,k=nrow(d),Article_n=nar(d),Contrast='Soil minus Non-soil'),as.data.frame(as.list(q)))
    }
  }
  pp<-bind(pairs)
  if(nrow(pp)){pp$p_Holm<-NA_real_;for(key in unique(paste(pp$Track,pp$Factor,pp$Model))){j<-which(paste(pp$Track,pp$Factor,pp$Model)==key);pp$p_Holm[j]<-p.adjust(pp$p[j],'holm')}}
  wr(bind(out),'joint_category_estimates');wr(pp,'pairwise_contrasts');wr(bind(medium),'medium_contrasts_all_models')
}

ldh_medium_context <- function() {
  rows<-coverage<-list()
  for(t in active_tracks){
    d<-ldh_members(t,'Medium_2','M3');d$Focal<-d$Medium_2
    for(v in c('time_log','dose_adjust')){
      a<-d[[v]][d$Medium_2=='Soil'];b<-d[[v]][d$Medium_2=='Non-soil'];lo<-max(min(a),min(b));hi<-min(max(a),max(b))
      coverage[[length(coverage)+1L]]<-data.frame(Track=t,Variable=v,Soil_share=mean(a>=lo&a<=hi),Nonsoil_share=mean(b>=lo&b<=hi),Common_lower=lo,Common_upper=hi,Both_media_articles=sum(tapply(as.character(d$Medium_2),d$Article_ID,function(x)length(unique(x)))==2))
    }
    time<-d$time_log;a<-time[d$Medium_2=='Soil'];b<-time[d$Medium_2=='Non-soil'];lo<-max(min(a),min(b));hi<-min(max(a),max(b))
    subsets<-list(Common_time=d[time>=lo&time<=hi,],Liq_only_nonsoil=d[d$Medium_3!='SaW',])
    for(n in names(subsets)){
      z<-model_data(subsets[[n]],c('Focal','Metal','dose_adjust','time_log'));f<-estimate_reg(z,t,'Medium_support',paste0('M3_',n),'Focal',c('Focal','Metal','dose_adjust','time_log'))
      val<-rep(NA_real_,5);names(val)<-c('IE','SE','CI_low','CI_high','p')
      if(!is.null(f$e)){X<-model.matrix(~Focal+Metal+dose_adjust+time_log,z);val<-ldh_infer(seq_along(f$e)==match('FocalSoil',colnames(X)),f$e,f$V,if(t=='B')nar(z)-1 else Inf)}
      rows[[length(rows)+1L]]<-cbind(data.frame(Track=t,Condition=n,k=nrow(z),Article_n=nar(z),Status=f$row$Status),as.data.frame(as.list(val)))
    }
    if(t!='B'){
      p<-file.path(root,'models',paste(t,'Medium_2.M3.rds',sep='.'))
      if(file.exists(p)){m<-readRDS(p);rr<-robust(m,cluster=d$Article_ID,adjust=TRUE,clubSandwich=FALSE);j<-match('FocalSoil',colnames(m$X));rows[[length(rows)+1L]]<-data.frame(Track=t,Condition='M3 source-cluster robust',k=nrow(d),Article_n=nar(d),Status='Estimated',IE=as.numeric(coef(rr))[j],SE=rr$se[j],CI_low=rr$ci.lb[j],CI_high=rr$ci.ub[j],p=rr$pval[j])}
    }
  }
  wr(bind(rows),'medium_robustness');wr(bind(coverage),'medium_common_support')
}
