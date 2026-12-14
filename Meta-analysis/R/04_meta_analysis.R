ldh_meta_analysis <- function() {
  rows<-list()
  for(t in active_tracks) {
    d<-get(t,envir=environment(ldh_meta_analysis));gg<-groups(d)
    for(g in names(gg)){
      r<-intercept(gg[[g]],t,g,save=TRUE)$result
      r$PI_low<-r$PI_high<-NA_real_
      if(t!='B'&&is.finite(r$IE)){s<-sqrt(r$SE^2+r$Tau2);r$PI_low<-r$IE-qnorm(.975)*s;r$PI_high<-r$IE+qnorm(.975)*s}
      rows[[length(rows)+1L]]<-r
    }
  }
  wr(bind(rows),'main_effects')
}
