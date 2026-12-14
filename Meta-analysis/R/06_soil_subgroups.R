# Executed 2026-11-30 soil-by-metal subgroup engine.
options(warn=1)
args <- module_args
root <- args[1]
track_only <- args[2]
focus <- if(length(args)>2L)args[3]else ""
suffix <- paste0(track_only,if(nzchar(focus))"_c0"else "")
suppressPackageStartupMessages(library(metafor))
set.seed(20261130L)
rd <- function(n) read.csv(file.path(root,"data",paste0(n,".csv")),fileEncoding="UTF-8",na.strings="",check.names=FALSE)
wr <- function(x,n) write.csv(do.call(rbind,x),file.path(root,"results",paste0(n,"_",suffix,".csv")),row.names=FALSE,na="",fileEncoding="UTF-8")
defs <- rd("definitions")
defs <- defs[defs$Track==track_only,]
if(nzchar(focus))defs <- defs[defs$Variable==focus,]
d <- rd("assignments")
groups <- split(d,d$Group_ID)
na <- NA_real_
nar <- function(x) length(unique(x$Article_ID))
crit <- function(df) if(is.finite(df))qt(.975,df)else qnorm(.975)
pval <- function(z,df) if(is.finite(df))2*pt(-abs(z),df)else 2*pnorm(-abs(z))
capture.output(sessionInfo(),file=file.path(root,"logs",paste0("sessionInfo_",suffix,".txt")))
pooled <- list(); tests <- list(); marginal <- list(); pairs <- list(); memberships <- list(); overlap <- list()
cache <- new.env(parent=emptyenv())

mixed <- function(z,X,key) {
  if(nrow(z)<=ncol(X))return(list(msg="Residual degrees of freedom unavailable",warn=""))
  sig <- digest::digest(list(z$Observation_ID,z$vi,unname(X),z$RR))
  if(exists(sig,cache,inherits=FALSE))return(get(sig,cache,inherits=FALSE))
  z$Article <- factor(z$Article_ID)
  warnings <- character()
  tryfit <- function(op) withCallingHandlers(tryCatch(rma.mv(RR,vi,mods=X,intercept=FALSE,
    random=~1|Article/Observation_ID,data=z,method="REML",sparse=TRUE,control=list(optimizer=op)),
    error=function(e){warnings <<- c(warnings,paste(op,conditionMessage(e)));NULL}),
    warning=function(w){warnings <<- c(warnings,conditionMessage(w));invokeRestart("muffleWarning")})
  op <- "nlminb"; f <- tryfit(op)
  if(is.null(f)){op <- "optim"; f <- tryfit(op)}
  warning <- paste(unique(warnings),collapse=" | ")
  if(is.null(f))return(list(msg="Model failed",warn=warning))
  if(any(!is.finite(c(coef(f),f$vb,f$sigma2)))||any(diag(f$vb)<=0))return(list(msg="Invalid fitted covariance",warn=warning))
  saveRDS(list(fit=f,Observation_ID=z$Observation_ID,X=X),file.path(root,"models",paste0(key,".rds")))
  w <- 1/z$vi; wx <- X*w
  proj <- tryCatch(sum(diag(solve(crossprod(X,wx),crossprod(wx)))),error=function(e)na)
  typical <- (nrow(z)-ncol(X))/(sum(w)-proj); tau <- sum(f$sigma2)
  ans <- list(beta=as.numeric(coef(f)),V=f$vb,tau=tau,src=f$sigma2[1],obs=f$sigma2[2],
    I2=if(is.finite(typical)&&typical>0)100*tau/(tau+typical)else na,
    warn=warning,bnd=any(f$sigma2<=1e-8),weak=sum(table(z$Article_ID)>1L)<2L,msg="Converged",
    df=Inf,method=paste("REML",op),file=paste0("models/",key,".rds"))
  assign(sig,ans,cache)
  ans
}

cluster_reg <- function(z,X,key) {
  cl <- factor(z$Article_ID); n <- nrow(z); p <- ncol(X); a <- nar(z)
  w <- 1/as.numeric(table(cl))[as.integer(cl)]
  m <- lm.wfit(X,z$RR,w)
  inv <- tryCatch(solve(crossprod(X,X*w)),error=function(e)NULL)
  if(is.null(inv))return(list(msg="Design covariance singular",warn=""))
  S <- rowsum(X*(w*m$residuals),cl)
  V <- inv%*%crossprod(S)%*%inv*(a/(a-1))*((n-1)/(n-p))
  if(any(!is.finite(V))||any(diag(V)<=0))return(list(msg="Invalid cluster covariance",warn=""))
  saveRDS(list(coefficients=m$coefficients,V=V,df=a-1,Observation_ID=z$Observation_ID,X=X),
          file.path(root,"models",paste0(key,".rds")))
  list(beta=unname(m$coefficients),V=V,tau=na,src=na,obs=na,I2=na,bnd=FALSE,weak=FALSE,df=a-1,
    warn="",msg="Converged",method="Equal article total weight; cluster CR1",file=paste0("models/",key,".rds"))
}

check_overlap <- function(z,columns,base,tag) {
  limited <- FALSE
  for(key in intersect(c("Dose_adjust","Time_log"),columns)) {
    rr <- tapply(z[[key]],z$Bin,range)
    lo <- max(vapply(rr,function(x)x[1],numeric(1)))
    hi <- min(vapply(rr,function(x)x[2],numeric(1)))
    limited <- limited || hi<=lo
    for(j in names(rr)) {
      ix <- z$Bin==j
      within <- ix & z[[key]]>=lo & z[[key]]<=hi
      a <- nar(z[within,])
      limited <- limited || a<2L
      overlap[[length(overlap)+1L]] <<- cbind(base,Model=tag,Covariate=key,Interval_order=as.integer(j),
        Interval_min=rr[[j]][1],Interval_max=rr[[j]][2],Common_min=lo,Common_max=hi,Overlap_k=sum(within),
        Overlap_articles=a,k=sum(ix))
    }
  }
  limited
}

trim_cells <- function(z,columns) {
  z <- z[complete.cases(z[,columns,drop=FALSE]),,drop=FALSE]
  repeat {
    old <- nrow(z)
    a <- tapply(z$Article_ID,z$Bin,function(x)length(unique(x)))
    z <- z[z$Bin %in% names(a)[which(a>=min_cell_sources)],,drop=FALSE]
    for(field in intersect(columns,c("Metal","Medium")))if(nrow(z)) {
      a <- tapply(z$Article_ID,z[[field]],function(x)length(unique(x)))
      z <- z[z[[field]] %in% names(a)[which(a>=3L)],,drop=FALSE]
    }
    if(old==nrow(z)||!nrow(z))break
  }
  z
}

joint <- function(base,dd,z,tag,columns,evidence) {
  z$Bin <- factor(z$Bin,levels=sort(unique(z$Bin)))
  for(field in intersect(columns,c("Metal","Medium"))) z[[field]] <- factor(z[[field]])
  actual <- columns[vapply(columns,function(x)length(unique(z[[x]]))>1L,logical(1))]
  n <- nrow(z); a <- nar(z); matched <- grepl("matched",tag)
  rec <- cbind(base,Model=tag,Matched=matched,Formula=paste(c(if(is_category)"Category"else"Interval",actual),collapse=" + "),
    Omitted_constant=paste(setdiff(columns,actual),collapse=" | "),k=n,Article_n=a,
    Included_intervals=paste(levels(z$Bin),collapse=","),Parameters=NA_integer_,Condition_number=na,
    QM=na,df=na,df_den=na,p_between=na,Tau2=na,Tau2_article=na,Tau2_obs=na,I2=na,Status="",Warnings="",Method="",Model_file="")
  finish <- function(status,w="") {
    rec$Status <- status; rec$Warnings <- w
    tests[[length(tests)+1L]] <<- rec
    invisible(NULL)
  }
  if(!is.na(evidence))return(finish(evidence))
  if(nlevels(z$Bin)<2L)return(finish("Fewer than two supported categories/intervals"))
  if(startsWith(tag,"M2")&&!"Metal"%in%actual)return(finish("Metal adjustment unavailable: fewer than two supported metals"))
  if(startsWith(tag,"M3")&&!length(setdiff(actual,"Metal")))return(finish("No further applicable varying adjustment covariate"))
  form <- reformulate(c("Bin",actual)); X <- model.matrix(form,z)
  np <- ncol(X); rec$Parameters <- np
  if(a<np+3L||n<=np||qr(X)$rank<np)return(finish("Insufficient source coverage for parameter count or rank"))
  cond <- kappa(scale(X[,-1,drop=FALSE]),exact=TRUE)
  rec$Condition_number <- cond
  if(!is.finite(cond)||cond>100)return(finish("Ill-conditioned design (condition number >100)"))
  low_support <- check_overlap(z,actual,base,tag)
  key <- paste(base$Group_ID,tag,sep=".")
  f <- if(base$Track=="B")cluster_reg(z,X,key)else mixed(z,X,key)
  if(is.null(f$beta))return(finish(f$msg,f$warn))
  j <- which(attr(X,"assign")==1L)
  q <- tryCatch(as.numeric(crossprod(f$beta[j],solve(f$V[j,j,drop=FALSE],f$beta[j]))),error=function(e)na)
  if(!is.finite(q)||q<0)return(finish("Invalid focal-block covariance",f$warn))
  rec$df <- length(j); rec$df_den <- if(is.finite(f$df))f$df else na
  rec$QM <- if(is.finite(f$df))q/length(j)else q
  formal <- !f$bnd&&!f$weak&&!low_support
  if(formal)rec$p_between <- if(is.finite(f$df))pf(rec$QM,length(j),f$df,lower.tail=FALSE)else pchisq(q,length(j),lower.tail=FALSE)
  rec$Method<-f$method; rec$Model_file<-f$file
  rec$Tau2<-f$tau; rec$Tau2_article<-f$src; rec$Tau2_obs<-f$obs; rec$I2<-f$I2
  memberships[[length(memberships)+1L]] <<- cbind(base,Model=tag,Observation_ID=z$Observation_ID,Article_ID=z$Article_ID,Interval_order=as.integer(as.character(z$Bin)))
  stat <- if(f$bnd)"Exploratory: variance component at boundary" else if(f$weak)"Exploratory: variance components weakly separated" else
    if(low_support)"Exploratory: limited interval overlap in adjustment covariates" else "Formal"
  means <- list(); vectors <- list()
  weights <- 1/as.numeric(table(z$Article_ID)[as.character(z$Article_ID)])
  weights <- weights/sum(weights)
  lab <- function(i)dd$Interval[dd$Interval_order==as.integer(i)]
  for(i in levels(z$Bin)) {
    cf <- z; cf$Bin <- factor(rep(i,n),levels=levels(z$Bin))
    L <- drop(crossprod(weights,model.matrix(form,cf)))
    est <- sum(L*f$beta); se <- sqrt(as.numeric(L%*%f$V%*%L)); k <- z$Bin==i
    vectors[[i]] <- L; means[[i]] <- est
    marginal[[length(marginal)+1L]] <<- cbind(base,Model=tag,Matched=matched,Interval=lab(i),Interval_order=as.integer(i),
       k=sum(k),Article_n=nar(z[k,]),Model_k=n,Model_Article_n=a,Pooled_IE=est,SE=se,
       CI_lower=est-crit(f$df)*se,CI_upper=est+crit(f$df)*se,p_IE=if(formal&&se>0)pval(est/se,f$df)else na,
       I2=f$I2,Tau2=f$tau,QM=rec$QM,p_between=rec$p_between,Status=stat,Estimate_type="Joint standardized interval IE")
  }
  jj <- as.integer(levels(z$Bin))
  cp <- if(is_category)t(combn(jj,2))else cbind(jj[(jj+1L)%in%jj],jj[(jj+1L)%in%jj]+1L)
  for(pair_index in seq_len(nrow(cp))) {
    i<-cp[pair_index,1]; i2_number<-cp[pair_index,2]
    i1<-as.character(i);i2<-as.character(i2_number);L<-vectors[[i2]]-vectors[[i1]]
    est<-means[[i2]]-means[[i1]];se<-sqrt(as.numeric(L%*%f$V%*%L))
    pairs[[length(pairs)+1L]] <<- cbind(base,Model=tag,Matched=matched,Interval_A=lab(i2),Interval_B=lab(i1),
      A_order=i2_number,B_order=i,Difference=est,SE=se,CI_lower=est-crit(f$df)*se,CI_upper=est+crit(f$df)*se,
      p_raw=if(formal&&se>0)pval(est/se,f$df)else na,k=n,Article_n=a,A_articles=nar(z[z$Bin==i2,]),
      B_articles=nar(z[z$Bin==i1,]),Status=stat)
  }
  finish(stat,f$warn)
}

base_cols <- c("Group_ID","Track","Scope","Variable","Variable_order","Series","Unit")
for(g in unique(defs$Group_ID)) {
  dd <- defs[defs$Group_ID==g,]; base <- dd[1,base_cols,drop=FALSE]
  is_category <- dd$Kind[1]=='Category'; min_cell_sources <- if(is_category)3L else 4L
  z <- groups[[g]]; if(is.null(z))z <- d[FALSE,]
  z <- z[order(z$Observation_ID),,drop=FALSE]; z$Bin <- z$Interval_order
  evidence <- if(dd$Allow_model[1]==1L)NA_character_ else if(!is.na(dd$Scope_note[1]))dd$Scope_note[1] else "Concentration definition unverified"
  for(i in seq_len(nrow(dd))) {
    b <- dd[i,]; obs <- z[z$Bin==b$Interval_order,]
    a <- nar(obs); k <- nrow(obs); rr <- obs$RR
    stat <- if(k==0L)"Empty interval" else if(!is.na(evidence))evidence else
      if(a<=2L)paste("Descriptive only:",a,"Article_ID(s)") else if(is_category && base$Track=="B" && a<5L)"Descriptive only: B categorical pooling requires at least five Article_IDs" else if(is_category && base$Track!="B" && k<10L)"Descriptive only: element-specific categorical pooling requires k>=10" else ""
    ans <- rep(na,9); warn <- ""; method <- ""; model_file <- ""
    if(stat=="") {
      if(base$Track=="B") {
        a_means <- unname(tapply(rr,obs$Article_ID,mean))
        boot <- replicate(2000L,mean(sample(a_means,length(a_means),TRUE)))
        if(sd(boot)>0) {
          ans[1:4] <- c(mean(a_means),sd(boot),quantile(boot,c(.025,.975)))
          method <- "Article means equal weighted; percentile bootstrap (2000)"
          model_file <- paste0("models/",g,".pooled.",i,".bootstrap.rds")
          saveRDS(list(Article_means=a_means,Bootstrap_means=boot,Observation_ID=obs$Observation_ID,Seed_protocol="set.seed(20261130) at start of each track run"),file.path(root,model_file))
          stat <- if(a==3L)"Exploratory: three Article_IDs" else "Formal"
        } else stat <- "Descriptive only: zero between-article variation in bootstrap"
      } else {
        f <- mixed(obs,matrix(1,k,1),paste(g,"pooled",i,sep="."))
        warn <- f$warn; stat <- f$msg
        if(!is.null(f$beta)) {
          se <- sqrt(f$V[1,1]); e <- f$beta[1]
          stat <- if(a==3L)"Exploratory: three Article_IDs" else if(f$bnd)"Exploratory: variance component at boundary" else
            if(f$weak)"Exploratory: variance components weakly separated" else "Formal"
          if(f$bnd&&a==3L)stat <- paste0(stat,"; variance component at boundary")
          ans <- c(e,se,e-qnorm(.975)*se,e+qnorm(.975)*se,if(stat=="Formal")pval(e/se,Inf)else na,f$I2,f$tau,f$src,f$obs)
          method <- f$method; model_file <- f$file
        }
      }
    }
    pooled[[length(pooled)+1L]] <- cbind(b[,c(base_cols,"Interval","Interval_order","Lower","Upper"),drop=FALSE],k=k,Article_n=a,
      Soil_k=sum(obs$Medium=="Soil"),Liq_k=sum(obs$Medium=="Liq"),SaW_k=sum(obs$Medium=="SaW"),
      RR_raw_mean=if(k)mean(rr)else na,RR_article_mean=if(k)mean(tapply(rr,obs$Article_ID,mean))else na,
      RR_min=if(k)min(rr)else na,RR_Q1=if(k)quantile(rr,.25)else na,RR_median=if(k)median(rr)else na,
      RR_Q3=if(k)quantile(rr,.75)else na,RR_IQR=if(k)IQR(rr)else na,RR_max=if(k)max(rr)else na,
      Pooled_IE=ans[1],SE=ans[2],CI_lower=ans[3],CI_upper=ans[4],p_IE=ans[5],I2=ans[6],
      Tau2=ans[7],Tau2_article=ans[8],Tau2_obs=ans[9],Status=stat,Method=method,Warnings=warn,Model_file=model_file,row.names=NULL)
  }
  zz <- trim_cells(z,character())
  joint(base,dd,zz,"M1",character(),evidence)
  cat(g,nrow(z),"\n")
}
wr(pooled,"pooled"); wr(tests,"tests"); wr(marginal,"marginal"); wr(pairs,"pairwise")
wr(memberships,"memberships"); wr(overlap,"overlap")
