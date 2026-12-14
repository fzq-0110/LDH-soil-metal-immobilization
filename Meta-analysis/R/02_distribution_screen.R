ldh_distribution_screen <- function() {
  # Historical screening cohort: do not silently replace by Track A or B.
  d<-rd('distribution_screen_3182');d$Eligible_screen<-FALSE;d$IQR_flag<-FALSE;d$Robust_Z_flag_recomputed<-FALSE;d$Robust_Z<-NA_real_
  summaries<-list()
  for(ii in split(seq_len(nrow(d)),interaction(d$Metal,d$Medium,drop=TRUE))) {
    ii<-ii[is.finite(d$RR[ii])];y<-d$RR[ii]
    if(!length(y))next
    q<-quantile(y,c(.25,.75),type=7);iq<-diff(q);med<-median(y);md<-median(abs(y-med))
    use<-length(y)>=15&&is.finite(iq)&&iq>0&&is.finite(md)&&md>0
    if(use){z<-.6745*(y-med)/md;d$Eligible_screen[ii]<-TRUE;d$IQR_flag[ii]<-y<q[1]-3*iq|y>q[2]+3*iq;d$Robust_Z[ii]<-z;d$Robust_Z_flag_recomputed[ii]<-abs(z)>3.5}
    summaries[[length(summaries)+1L]]<-data.frame(Metal=d$Metal[ii[1]],Medium=d$Medium[ii[1]],k=length(y),Eligible=use,Q1=q[1],Q3=q[2],IQR=iq,MAD=md)
  }
  d$Any_distribution_flag<-d$IQR_flag|d$Robust_Z_flag_recomputed
  d$Automatically_excluded<-FALSE
  wr(d,'distribution_screen_all');wr(d[d$Any_distribution_flag,],'distribution_screen_flagged');wr(bind(summaries),'distribution_screen_groups')
}
