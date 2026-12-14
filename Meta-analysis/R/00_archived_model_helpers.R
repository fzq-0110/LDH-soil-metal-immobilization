stats<-function(f,d,X=NULL) {
 if(is.null(f))return(c(Tau2=NA,Tau2_article=NA,Tau2_obs=NA,I2=NA,I2_article=NA,I2_obs=NA,Typical_vi=NA,QE=NA,QE_p=NA))
 X<-f$X
 w<-1/d$v
 WX<-X*w
 typical<-(nrow(d)-ncol(X))/(sum(w)-sum(diag(solve(crossprod(X,WX),crossprod(WX)))))
 vv<-f$sigma2;tau<-sum(vv);den<-tau+typical
 c(Tau2=tau,Tau2_article=vv[1],Tau2_obs=vv[2],I2=100*tau/den,I2_article=100*vv[1]/den,I2_obs=100*vv[2]/den,
   Typical_vi=typical,QE=f$QE,QE_p=f$QEp)
}
capture_fit<-function(d,X,min_articles=5L) {
 warn<-character();err<-""
 empty<-function(s)list(m=NULL,status=s,warnings="",attempt="None")
 if(nrow(d)<10L||nar(d)<min_articles)return(empty("Insufficient rows or articles"))
 if(qr(X)$rank<ncol(X))return(empty("Rank deficient"))
 d$Article<-factor(d$Article_ID);d$Obs<-d$Observation_ID
 fit<-function(optimizer)withCallingHandlers(tryCatch(
   rma.mv(RR,v,mods=X,intercept=FALSE,random=~1|Article/Obs,data=d,slab=Obs,method="REML",
          sparse=TRUE,control=list(optimizer=optimizer)),
   error=function(e){err<<-conditionMessage(e);NULL}),
   warning=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart("muffleWarning")})
 m<-fit("nlminb");used<-"nlminb"
 if(is.null(m)) {
   warn<-c(warn,paste("nlminb:",err))
   used<-"optim"
   m<-fit("optim")
 }
 if(!is.null(m))stopifnot(m$k==nrow(d),identical(as.character(m$slab),d$Observation_ID))
 list(m=m,status=if(is.null(m))err else "Converged",warnings=paste(unique(warn),collapse=" | "),attempt=used)
}
B_summary<-function(d,boot=2000L) {
 z<-tapply(d$RR,d$Article_ID,mean);n<-length(z)
 if(n<5L)return(c(IE=NA,SE=NA,CI_low=NA,CI_high=NA,p=NA))
 bs<-replicate(boot,mean(sample(z,n,TRUE)))
 c(IE=mean(z),SE=sd(bs),CI_low=unname(quantile(bs,.025)),CI_high=unname(quantile(bs,.975)),p=NA)
}
m_stats<-function(m) if(is.null(m))setNames(rep(NA_real_,5),c("IE","SE","CI_low","CI_high","p")) else
 c(IE=as.numeric(coef(m))[1],SE=m$se[1],CI_low=m$ci.lb[1],CI_high=m$ci.ub[1],p=m$pval[1])
intercept<-function(d,track,group,save=FALSE,min_articles=5L) {
 if(track=="B") {
   e<-B_summary(d);f<-list(m=NULL,status=if(is.finite(e[1]))"Article bootstrap" else "Insufficient articles",warnings="",attempt="Bootstrap")
 } else {
   f<-capture_fit(d,matrix(1,nrow(d),1),min_articles)
   e<-m_stats(f$m)
 }
 if(save&&!is.null(f$m))saveRDS(f$m,file.path(root,"models",paste0(track,"_",gsub("[^a-zA-Z0-9]+","_",group),".rds")))
 out<-data.frame(Track=track,Group=group,k=nrow(d),Articles=nar(d),Raw_mean=if(nrow(d))mean(d$RR) else NA,
   Status=f$status,Warnings=f$warnings,Optimizer=f$attempt,t(e),t(stats(f$m,d)),row.names=NULL)
 list(result=out,model=f$m)
}
groups<-function(d) {
 g<-list(Overall=d,Soil=d[d$Medium_2=="Soil",],"Non-soil"=d[d$Medium_2=="Non-soil",])
 for(m in levels(d$Medium_3))if(m!="Soil")g[[m]]<-d[d$Medium_3==m,]
 for(k in levels(d$Metal)) {
  g[[k]]<-d[d$Metal==k,]
  for(m in levels(d$Medium_3))g[[paste(k,m,sep=" | ")]]<-d[d$Metal==k&d$Medium_3==m,]
 }
 g
}
