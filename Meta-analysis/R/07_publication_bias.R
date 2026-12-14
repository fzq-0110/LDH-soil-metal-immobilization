ldh_publication_bias <- function() {
  tests<-funnel<-list()
  for(t in intersect(active_tracks,c('A','C')))for(g in c('Overall','Soil','Non-soil','Liq','SaW','As','Cd','Pb','Cr','Cu','Zn')){
    d<-groups(get(t,envir=environment(ldh_publication_bias)))[[g]];path<-ldh_model_path(t,g)
    r<-data.frame(Track=t,Group=g,k=nrow(d),Article_n=nar(d),Slope=NA_real_,SE=NA_real_,CI_low=NA_real_,CI_high=NA_real_,p=NA_real_,Status='Fewer than 10 source groups or no pooled model')
    if(file.exists(path)){
      m<-readRDS(path)
      z<-bind(lapply(split(d,d$Article_ID),function(a){w<-1/(a$v+m$sigma2[2]);data.frame(Article_ID=a$Article_ID[1],k=nrow(a),IE=weighted.mean(a$RR,w),SE=sqrt(1/sum(w)))}))
      funnel[[length(funnel)+1L]]<-cbind(Track=t,Group=g,z)
      if(nrow(z)>=10){f<-tryCatch(rma.uni(IE,SE^2,mods=~SE,data=z,method='REML',test='knha'),error=function(e)NULL);if(!is.null(f)){r$Slope<-as.numeric(coef(f))[2];r$SE<-f$se[2];r$CI_low<-f$ci.lb[2];r$CI_high<-f$ci.ub[2];r$p<-f$pval[2];r$Status<-'Source-level Egger-type; REML and Knapp-Hartung'}}
    }
    tests[[length(tests)+1L]]<-r
  }
  wr(bind(tests),'source_level_egger');wr(bind(funnel),'source_level_funnel_data')
  for(g in c('Overall','Soil'))if('A'%in%active_tracks){
    d<-groups(A)[[g]];z<-bind(funnel);z<-z[z$Track=='A'&z$Group==g,];m<-readRDS(ldh_model_path('A',g));mu<-as.numeric(coef(m))
    write_plot(paste0('funnel_A_',g),{
      par(mfrow=c(1,2),mar=c(4,4,3,1))
      for(a in list(data.frame(IE=d$RR,SE=sqrt(d$v)),z)){
        lim<-max(a$SE);plot(a$IE,a$SE,pch=19,col='#315E75',ylim=c(lim,0),xlab='Immobilization efficiency',ylab='Standard error');abline(v=mu,lty=2);s<-seq(0,lim,length.out=100);lines(mu-1.96*s,s,lty=2);lines(mu+1.96*s,s,lty=2)
      }
    },width=10,height=5)
  }
}
