ldh_figures <- function() {
  x<-rd('main_effects','results');x<-x[x$Group%in%c('Overall','Soil','Non-soil','As','Cd','Pb','Cr','Cu','Zn')&is.finite(x$IE),]
  write_plot('pooled_effects',{
    z<-x[order(x$Group,x$Track),];y<-rev(seq_len(nrow(z)));cols<-c(A='#244E68',B='#C08B38',C='#559477')[z$Track]
    par(mar=c(4,10,2,1));plot(z$IE,y,xlim=range(c(z$CI_low,z$CI_high),finite=TRUE),yaxt='n',pch=19,col=cols,xlab='Immobilization efficiency and 95% CI',ylab='');segments(z$CI_low,y,z$CI_high,y,col=cols);axis(2,at=y,labels=paste(z$Track,z$Group),las=1,cex.axis=.75);abline(v=0,lty=2)
  },height=9)
  if(file.exists(file.path(root,'results','medium_contrasts_all_models.csv'))){
    a<-rd('medium_contrasts_all_models','results');a<-a[a$Model%in%c('M1_matched_M3','M2_matched_M3','M3'),]
    write_plot('matched_medium_contrasts',{
      y<-rev(seq_len(nrow(a)));par(mar=c(4,12,2,1));plot(a$IE,y,xlim=range(c(a$CI_low,a$CI_high),finite=TRUE),pch=19,yaxt='n',xlab='Soil minus non-soil IE',ylab='');segments(a$CI_low,y,a$CI_high,y);axis(2,at=y,labels=paste(a$Track,a$Model),las=1);abline(v=0,lty=2)
    })
  }
}
