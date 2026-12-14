# Archived v2 moderator engine; global objects are supplied by scripts/run.R.

regress<-list(); coefficients<-list(); contrasts<-list(); inputs<-list(); selected<-list()
describe<-function(s) paste(s,collapse=" + ")
model_data<-function(d,terms,restrict=NULL,min_per_level=3L) {
 if(!is.null(restrict))d<-d[d$Observation_ID%in%restrict,]
 d<-d[complete.cases(d[unique(c(terms,"RR"))]),,drop=FALSE]
 # Remove categorical levels supported by fewer than three independent articles.
 repeat {
   old<-nrow(d)
   for(k in terms) if(!is.numeric(d[[k]])&&nrow(d)) {
     n<-tapply(d$Article_ID,d[[k]],function(x)length(unique(x)))
     d<-d[d[[k]] %in% names(n)[n>=min_per_level],,drop=FALSE]
   }
   if(nrow(d)==old)break
 }
 d<-droplevels(d)
 for(k in terms)if(is.character(d[[k]]))d[[k]]<-factor(d[[k]])
 d
}
estimate_reg<-function(d,track,fac,tag,focal,terms,save=FALSE) {
 n<-nrow(d);arts<-nar(d)
 header<-data.frame(Track=track,Factor=fac,Model=tag,Formula=describe(terms),k=n,Articles=arts,
                    Condition_number=NA_real_,QM=NA_real_,df=NA_integer_,p=NA_real_,Status="",Warnings="",Optimizer="")
 m<-NULL
 V<-NULL
 e<-NULL
 out<-function()list(row=cbind(header,t(stats(m,d))),fit=m,V=V,e=e,d=d)
 if(n<10||arts<5L){header$Status<-"Insufficient rows or articles";return(out())}
 if(any(vapply(terms,function(k)length(unique(d[[k]]))<2L,logical(1)))) {
  header$Status<-"Constant factor or covariate";return(out())
 }
 X<-model.matrix(reformulate(terms),d)
 p<-ncol(X)
 if(qr(X)$rank<p || arts<p+3L || (startsWith(tag,"M3")&&arts<15L)) {
   header$Status<-"Rank deficient or insufficient articles for adjustment";return(out())
 }
 header$Condition_number<-kappa(scale(X[,-1,drop=FALSE]),exact=TRUE)
 if(!is.finite(header$Condition_number)||header$Condition_number>100) {
   header$Status<-"Ill-conditioned design";return(out())
 }
 j<-which(attr(X,"assign")==match(focal,terms))
 if(track=="B") {
   cl<-as.integer(factor(d$Article_ID));w<-1/as.numeric(table(cl))[cl]
   mod<-lm.wfit(X,d$RR,w);e<-mod$coefficients
   bread<-solve(crossprod(X,X*w))
   score<-rowsum(X*(w*mod$residuals),cl)
   V<-bread%*%crossprod(score)%*%bread*(arts/(arts-1))*((n-1)/(n-p))
   df<-arts-1
   crit<-qt(.975,df); se<-sqrt(pmax(0,diag(V)))
   pvals<-2*pt(-abs(e/se),df)
   header$Status<-"Article-balanced CR1"
   header$Optimizer<-"WLS"
 } else {
   f<-capture_fit(d,X)
   header$Status<-f$status;header$Warnings<-f$warnings;header$Optimizer<-f$attempt
   if(is.null(f$m))return(out())
   m<-f$m
   V<-m$vb;e<-setNames(as.numeric(coef(m)),colnames(X))
   crit<-qnorm(.975);se<-m$se;pvals<-m$pval
   if(save)saveRDS(m,file.path(root,"models",paste(track,fac,tag,"rds",sep=".")))
 }
 Fstat<-tryCatch(as.numeric(crossprod(e[j],solve(V[j,j,drop=FALSE],e[j]))),error=function(e)NA_real_)
 header$QM<-if(track=="B")Fstat/length(j) else Fstat
 header$df<-length(j)
 header$p<-if(track=="B")pf(header$QM,length(j),df,lower.tail=FALSE) else pchisq(Fstat,length(j),lower.tail=FALSE)
 coefficients[[length(coefficients)+1L]]<<-data.frame(Track=track,Factor=fac,Model=tag,Term=colnames(X),Focal=seq_along(e)%in%j,
   IE=unname(e),SE=se,CI_low=unname(e-crit*se),CI_high=unname(e+crit*se),p=pvals,Articles=arts,k=n,row.names=NULL)
 inputs[[length(inputs)+1L]]<<-data.frame(Track=track,Factor=fac,Model=tag,Observation_ID=d$Observation_ID,Article_ID=d$Article_ID)
 if(fac%in%c("SYDX","Medium_2")) {
   lv<-levels(d[[focal]])
   for(a in seq_along(lv))if(a>1L)for(b in seq_len(a-1L)) {
    q<-rep(0,p)
    if(a>1L)q[j[a-1L]]<-1
    if(b>1L)q[j[b-1L]]<- -1
    est<-sum(q*e);sd<-sqrt(as.numeric(crossprod(q,V%*%q)))
    # Difference and CI on IE proportion scale.
    contrasts[[length(contrasts)+1L]]<<-data.frame(Track=track,Factor=fac,Model=tag,
     Contrast=paste(lv[a],lv[b],sep=" - "),IE=est,SE=sd,CI_low=est-crit*sd,CI_high=est+crit*sd,
     p=if(track=="B")2*pt(-abs(est/sd),df) else 2*pnorm(-abs(est/sd)),k=n,Articles=arts)
   }
 }
 out()
}
refit_factors<-function(d,track,idx,fac,field,typ) {
 if(typ=="log")d[[field]]<-safe_log(d[[field]])
 if(typ=="linear")d[[field]]<-num(d[[field]])
 if(fac=="Divalent_Trivalent")d[[field]][d[[field]]<=0]<-NA_real_
 if(fac=="Endpoint_family")d[[field]][d[[field]]=="Unknown"]<-NA
 # Avoid including a constant medium covariate in soil-only or liquid-only subsets.
 d<-d[!is.na(d[[field]]),,drop=FALSE]
 d$Focal<-d[[field]]
 if(typ=="cat")d$Focal<-factor(d$Focal)
 m2<-if(fac=="Metal")"Focal" else c("Focal","Metal")
 medium<-if(fac%in%c("SYDX","Medium_2"))character() else "Medium_3"
 dose<-if(fac=="Material_Concentration")character() else "dose_adjust"
 time<-if(fac=="Reaction_Time")character() else "time_log"
 core<-c(medium,dose,time)
 core<-core[vapply(core,function(k)length(unique(na.omit(d[[k]])))>1L,logical(1))]
 m3<-c(m2,core)
 fm<-list(M1="Focal",M2=m2,M3=m3)
 if(fac=="Metal")fm$M2<-NULL
 if(fac %in% c("Medium_2","SYDX")) {
   fm$M3_year<-c(m3,"year_c")
   fm$M3_pH<-c(m3,"Initial_pH")
 }
 main<-list()
 for(n in names(fm)) {
   z<-model_data(d,fm[[n]])
   main[[n]]<-estimate_reg(z,track,fac,n,"Focal",fm[[n]],save=track!="B")
 }
 if(fac=="Metal") {
   skip<-main$M1$row
   skip$Model<-"M2";skip$Status<-"Not applicable: Factor is Metal";skip$QM<-skip$p<-skip$df<-NA
   main$M2<-list(row=skip)
 }
 target<-main$M3
 if(!is.null(target$e) && !identical(fm$M1,fm$M3))for(n in setdiff(intersect(c("M1","M2"),names(fm)),"none")) {
   z<-model_data(d,fm[[n]],target$d$Observation_ID)
   stopifnot(identical(z$Observation_ID,target$d$Observation_ID))
   main[[paste0(n,"_matched_M3")]]<-estimate_reg(z,track,fac,paste0(n,"_matched_M3"),"Focal",fm[[n]])
 }
 if(fac%in%c("SYDX","Medium_2"))for(n in c("M1","M2","M3"))selected[[paste(track,fac,n,sep="|")]]<<-main[[n]]
 bind(lapply(main,function(z)z$row))
}
