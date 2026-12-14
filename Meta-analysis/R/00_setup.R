# Portable context for the archived LDH analyses. No absolute paths or auto-installs.
suppressPackageStartupMessages(library(metafor))
ldh_initialize <- function(project, output, tracks=c('A','B','C')) {
  project <<- normalizePath(project,winslash='/',mustWork=TRUE)
  input <<- file.path(project,'data','input')
  dir.create(output,recursive=TRUE,showWarnings=FALSE)
  root <<- normalizePath(output,winslash='/',mustWork=TRUE)
  for(n in c('results','models','figures','logs'))dir.create(file.path(root,n),showWarnings=FALSE)
  active_tracks <<- tracks
  snapshot <<- read.csv(file.path(input,'analysis_snapshot.csv'),fileEncoding='UTF-8',na.strings=c('','NA'),check.names=FALSE,stringsAsFactors=FALSE)
  stopifnot(nrow(snapshot)==3182,!anyDuplicated(snapshot$Observation_ID),length(unique(snapshot$Article_ID))==98)
  raw <- list(A=snapshot[snapshot$Eligible_A_v2==1,],B=snapshot[snapshot$Eligible_B==1,],C=snapshot[is.finite(snapshot$vi_Cv2)&snapshot$vi_Cv2>0,])
  for(t in c('A','B','C')) {
    d <- raw[[t]]
    stopifnot(nrow(d)==c(A=1478,B=3080,C=1540)[t],length(unique(d$Article_ID))==c(A=59,B=94,C=61)[t],!anyDuplicated(d$Observation_ID),all(is.finite(d$RR)))
    d$v <- if(t=='A')d$vi_observed else if(t=='C')d$vi_Cv2 else NA_real_
    if(t!='B')stopifnot(all(is.finite(d$v)&d$v>0))
    d$Medium_2 <- factor(d$Medium_2,levels=c('Non-soil','Soil'))
    d$Medium_3 <- factor(d$Medium_3,levels=c('Liq','SaW','Soil'))
    d$Metal <- factor(d$Metal,levels=c('Cd',sort(setdiff(unique(d$Metal),'Cd'))))
    d$dose_log <- safe_log(d$Dose_mass_units)
    d$time_log <- safe_log(d$Reaction_Time) # Frozen Reaction_Time is in days.
    d$dose_adjust <- d$dose_log-ave(d$dose_log,d$Medium_3,FUN=function(x)median(x,na.rm=TRUE))
    d$year_c <- num(d$Year)-2024
    assign(t,d,envir=environment(ldh_initialize))
  }
  config <<- read.csv(file.path(input,'variable_definitions.csv'),fileEncoding='UTF-8',check.names=FALSE)
  set.seed(20261114L)
  capture.output(sessionInfo(),file=file.path(root,'logs','sessionInfo.txt'))
  invisible(TRUE)
}
num <- function(x)suppressWarnings(as.numeric(x))
safe_log <- function(x){x<-num(x);log10(ifelse(x>0,x,NA_real_))}
nar <- function(d)length(unique(d$Article_ID))
bind <- function(x) {
  x<-Filter(function(z)!is.null(z)&&NROW(z)>0,x)
  if(!length(x))return(data.frame())
  nm<-unique(unlist(lapply(x,names)))
  do.call(rbind,lapply(x,function(z){for(n in setdiff(nm,names(z)))z[[n]]<-NA;z[nm]}))
}
rd <- function(n,where='data') {
  if(where=='data'&&n%in%c('A','B','C'))return(get(n,envir=environment(rd)))
  p<-if(where=='results')file.path(root,'results',paste0(n,'.csv'))else file.path(input,paste0(n,'.csv'))
  read.csv(p,fileEncoding='UTF-8',na.strings=c('','NA'),check.names=FALSE,stringsAsFactors=FALSE)
}
wr <- function(x,n)write.csv(x,file.path(root,'results',paste0(n,'.csv')),row.names=FALSE,na='',fileEncoding='UTF-8')
write_plot <- function(name,expr,width=7,height=5){pdf(file.path(root,'figures',paste0(name,'.pdf')),width=width,height=height);on.exit(dev.off());force(expr)}
ldh_model_path <- function(track,group)file.path(root,'models',paste0(track,'_',gsub('[^a-zA-Z0-9]+','_',group),'.rds'))
ldh_infer <- function(L,b,V,df=Inf){e<-sum(L*b);vv<-as.numeric(crossprod(L,V%*%L));if(vv< -1e-10)return(rep(NA_real_,5));se<-sqrt(max(0,vv));q<-qt(.975,df);c(IE=e,SE=se,CI_low=e-q*se,CI_high=e+q*se,p=if(se>0)2*pt(-abs(e/se),df)else NA_real_)}
ldh_cr1 <- function(d,X){g<-nar(d);n<-nrow(d);p<-ncol(X);cl<-factor(d$Article_ID);w<-1/as.numeric(table(cl))[cl];m<-lm.wfit(X,d$RR,w);bread<-solve(crossprod(X,X*w));scores<-rowsum(X*(w*m$residuals),cl);V<-bread%*%crossprod(scores)%*%bread*(g/(g-1))*((n-1)/(n-p));list(beta=m$coefficients,V=V,df=g-1)}

ldh_focal_data <- function(d,fac) {
  q<-config[match(fac,config$Factor),];v<-d[[q$Field]]
  if(q$Type=='log')v<-safe_log(v)
  if(q$Type=='linear')v<-num(v)
  if(fac=='Divalent_Trivalent')v[v<=0]<-NA
  if(fac=='Endpoint_family')v[v=='Unknown']<-NA
  if(q$Type=='cat')v<-factor(v)
  d$Focal<-v;d
}
ldh_members <- function(track,fac,model) {
  # Frozen membership makes the published matched-cohort comparison explicit.
  all<-rd('moderator_membership')
  ids<-all$Observation_ID[all$Track==track&all$Factor==fac&all$Model==model]
  d<-get(track,envir=environment(ldh_members));j<-match(ids,d$Observation_ID)
  stopifnot(length(ids)>0,!anyNA(j));d<-d[j,];stopifnot(identical(d$Observation_ID,ids))
  droplevels(ldh_focal_data(d,fac))
}
