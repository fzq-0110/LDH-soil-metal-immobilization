ldh_collect_soil <- function(dest) {
  read<-function(p)read.csv(p,fileEncoding='UTF-8',na.strings=c('','NA'),check.names=FALSE)
  save<-function(x,n)write.csv(x,file.path(dest,paste0(n,'.csv')),row.names=FALSE,na='',fileEncoding='UTF-8')
  lookup<-read(file.path(dest,'data/panel_lookup.csv'));pp<-qq<-cc<-list()
  spath<-file.path(dest,'results/B_sparse_exploratory.csv');sparse<-if(file.exists(spath))read(spath)else data.frame()
  for(t in active_tracks){
    p<-read(file.path(dest,'results',paste0('pooled_',t,'.csv')));q<-read(file.path(dest,'results',paste0('tests_',t,'.csv')));c<-read(file.path(dest,'results',paste0('pairwise_',t,'.csv')))
    meta<-lookup[match(p$Group_ID,lookup$Panel_ID),]
    p$Metal<-meta$Metal;p$Kind<-meta$Kind;p$Variable_CN<-meta$Variable_CN
    p$Model_IE<-p$Pooled_IE;p$Original_CI_lower<-p$CI_lower;p$Original_CI_upper<-p$CI_upper;p$Original_model_file<-p$Model_file;p$IE<-ifelse(is.finite(p$Pooled_IE),p$Pooled_IE,p$RR_article_mean)
    p$Estimate_type<-ifelse(is.finite(p$Model_IE),'Original-support model/summary',ifelse(p$k>0,'Article-equal descriptive mean; no mean CI','Empty cell'))
    if(t=='B'&&nrow(sparse)){
      j<-match(paste(p$Group_ID,p$Interval_order),paste(sparse$Group_ID,sparse$Interval_order));use<-!is.finite(p$Model_IE)&!is.na(j)
      p$IE[use]<-sparse$IE[j[use]];p$CI_lower[use]<-sparse$CI_low[j[use]];p$CI_upper[use]<-sparse$CI_high[j[use]];p$SE[use]<-sparse$SE[j[use]];p$Estimate_type[use]<-'Additional exploratory B source bootstrap'
      p$Model_file[use]<-sparse$Model_file[j[use]];p$Method[use]<-'Additional exploratory source bootstrap (2000)'
    }
    qmeta<-lookup[match(q$Group_ID,lookup$Panel_ID),];q$Metal<-qmeta$Metal;q$Kind<-qmeta$Kind;q$p_BH_track_metal<-NA_real_
    for(m in unique(q$Metal)){ix<-which(q$Metal==m);q$p_BH_track_metal[ix]<-p.adjust(q$p_between[ix],'BH',n=length(ix))}
    if(nrow(c)){
      cmeta<-lookup[match(c$Group_ID,lookup$Panel_ID),];c$Metal<-cmeta$Metal;c$Kind<-cmeta$Kind;c$p_Holm<-NA_real_
      for(g in unique(c$Group_ID)){ix<-which(c$Group_ID==g);c$p_Holm[ix]<-p.adjust(c$p_raw[ix],'holm')}
    }
    p$p_between_M1<-q$p_between[match(p$Group_ID,q$Group_ID)];p$p_BH_track_metal<-q$p_BH_track_metal[match(p$Group_ID,q$Group_ID)]
    pp[[t]]<-p;qq[[t]]<-q;cc[[t]]<-c
  }
  save(bind(pp),'soil_subgroups_all_ABC');save(bind(qq),'soil_omnibus');save(bind(cc),'soil_pairwise')
}
