# Archived one-component REML and L0 sensitivity helpers.
profile_tau <- function(y,v,X) {
  objective <- function(tau) {
    vi <- v+tau; w <- 1/vi
    V <- crossprod(X,X*w)
    C <- tryCatch(chol(V),error=function(e)NULL)
    if(is.null(C))return(Inf)
    beta <- backsolve(C,forwardsolve(t(C),crossprod(X,w*y)))
    resid <- drop(y-X%*%beta)
    sum(log(vi)) + 2*sum(log(diag(C))) + sum(w*resid^2)
  }
  upper <- max(1,10*var(y),10*max(v))
  grid <- c(0,exp(seq(log(max(1e-15,min(v)/10)),log(upper),length.out=36L)))
  vals <- vapply(grid,objective,numeric(1))
  low <- which(is.finite(vals)&vals<=c(Inf,head(vals,-1))&vals<=c(tail(vals,-1),Inf))
  if(!length(low))return(NA_real_)
  trial <- c(0,vapply(low,function(i)optimize(objective,grid[c(max(1L,i-1L),min(length(grid),i+1L))],tol=1e-11)$minimum,numeric(1)))
  trial[which.min(vapply(trial,objective,numeric(1)))]
}

profile_regression <- function(y,v,X) {
  tau <- profile_tau(y,v,X)
  if(!is.finite(tau))return(NULL)
  X0 <- X/v
  inv0 <- tryCatch(chol2inv(chol(crossprod(X,X0))),error=function(e)NULL)
  w <- 1/(v+tau)
  V <- tryCatch(chol2inv(chol(crossprod(X,X*w))),error=function(e)NULL)
  if(is.null(V)||is.null(inv0))return(NULL)
  beta <- drop(V%*%crossprod(X,y*w))
  fitted0 <- drop(X%*%(inv0%*%crossprod(X0,y)))
  typical <- (length(y)-ncol(X))/(sum(1/v)-sum(diag(inv0%*%crossprod(X0))))
  list(b=beta,vb=V,se=sqrt(diag(V)),tau2=tau,I2=if(is.finite(typical)&&typical>0)100*tau/(tau+typical)else na,
       QE=sum((y-fitted0)^2/v),engine="Profile REML GLS")
}

profile_trimfill <- function(z,f,side) {
  # L0 signed-rank estimate and the same trim/re-estimate/fill rule as metafor.
  y <- z$RR; v <- z$Variance; k<-length(y)
  flip <- if(side=="right")-1 else 1
  ord <- order(flip*y); y1<-flip*y[ord]; v1<-v[ord]
  estimate <- function(y,v){
    tau<-profile_tau(y,v,matrix(1,length(y),1))
    if(!is.finite(tau))stop("L0 profile REML not estimable")
    w<-1/(v+tau)
    c(mu=sum(y*w)/sum(w),se=sqrt(1/sum(w)))
  }
  states <- integer(); miss <- 0L
  for(iter in 1:1000) {
    if(miss>=k-1L||miss%in%states)stop("L0 trim-and-fill did not stabilize")
    states<-c(states,miss)
    keep<-seq_len(k-miss)
    center<-unname(estimate(y1[keep],v1[keep])["mu"])
    above<-y1>center
    signed<-sum(rank(abs(y1-center),ties.method="first")[above])
    count<-max(0L,round((4*signed-k*(k+1))/(2*k-1)))
    if(count==miss)break
    miss<-count
  }
  a <- if(miss)estimate(c(y,flip*(2*center-tail(y1,miss))),c(v,tail(v1,miss)))else c(mu=f$b[1],se=f$se[1])
  list(k0=miss,b=unname(a[1]),ci.lb=unname(a[1]-qnorm(.975)*a[2]),ci.ub=unname(a[1]+qnorm(.975)*a[2]),side=side)
}

