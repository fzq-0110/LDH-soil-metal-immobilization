for(track in active_tracks) {
 d<-get(track)
 for(i in seq_len(nrow(config))) {
   reg<-refit_factors(d,track,i,config$Factor[i],config$Field[i],config$Type[i])
   regress[[length(regress)+1L]]<-reg
 }
 message("Moderators complete ",track)
}
rr<-bind(regress)
primary<-!rr$Factor%in%c("Metal","Medium_2","SYDX") & rr$Model%in%c("M1","M2","M3")
rr$p_BH<-NA_real_
for(t in unique(rr$Track))for(m in c("M1","M2","M3")) {
 j<-which(primary&rr$Track==t&rr$Model==m)
 rr$p_BH[j]<-p.adjust(rr$p[j],method="BH")
}
rr$Multiplicity_family<-ifelse(primary,"Exploratory FDR by track and adjustment stage",
 ifelse(rr$Factor%in%c("Metal","Medium_2","SYDX"),"Core comparisons","Sensitivity"))
wr(rr,"moderator_models")
wr(bind(coefficients),"moderator_coefficients")
wr(bind(contrasts),"medium_contrasts")
wr(bind(inputs),"model_membership")
wr(rr[rr$Factor%in%c("Metal","Medium_2","SYDX"),],"core_tests")

