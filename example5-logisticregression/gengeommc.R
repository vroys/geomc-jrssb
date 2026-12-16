require(cubature)
require(mcmcse)
require(matrixcalc)
require(cubature)
require(magrittr)
require(mcmc)
source('auxifns.R')
#' @description geom_mc is a geometric approach to produce Markov chain samples from a target distribution.
#' The target can be a pmf or pdf.
#' @param k is the no. of distributions in the mixture
#' @param n.iter is the no. of samples needed
#' @param initial is the intial values
#' @param eps is the value for epsilon perturbation
#' @param ind is False if either f (the base density) or g (the approximate target density) depends on x. Default is True.
#' @param gaus is True if both f and g are normal distributions. Default is True.
#' @param imp is a vector of three elements. If gaus is TRUE, then the imp argument is not used.
#' imp[1] is False  if numerical integration is used, otherwise, importance sampling is used. Default is False.
#' imp[2] (n.samp) is no of samples in importance sampling,
#' imp[3] (samp.base) is True if samples from f is used, otherwise samples from g is used. Default is False.
#' @param mean.base is the mean of the base density f, needs to be written as a function of current value x.
#' @param var.base is the covariance matrix of the base density f, needs to be written as a function of current value x.
#' @param log.target is the logarithm of the (un-normalized) target density function, needs to be written as a function of the current value x
#' @param dens.base is the density function of the base density f, needs to be written as a function of the proposed value y and the current value x, although it may not depend on x.
#' @param samp.base is the function to draw from the base density f, needs to be written as a function of current value x.
#' @param mean.ap.tar is the mean of the density g, needs to be written as a function of current value x.
#' @param var.ap.tar is the covariance matrix of the density g, needs to be written as a function of current value x.
#' @param dens.ap.tar is the vector of density functions g_i(y|x), i=1,dots,k;, needs to be written as a function of the proposed value y and the current value x, although it may not depend on x.
#' @param samp.ap.tar is the function to draw from the base density g, needs to be written as a function of (current value x, the indicator of mixing component kk)

#' @return The function returns a list with the following elements:
#'  \item{\code{samples}}{A matrix containing the MCMC samples. Each column is one sample.}
#' \item{\code{acceptance.rate}}{The acceptance rate.}


ggeom_mc=function(k,n_iter,initial,eps,ind=TRUE,gaus=TRUE,imp=c(FALSE,n.samp=1000,samp.base=FALSE),a=rep(.5,k),log_psi=log.target,dens_f=dens.base,samp_f=samp.base,dens_g=dens.ap.tar,samp_g=samp.ap.tar,mu_f=mean.base,sig_f=var.base,mu_g=mean.ap.tar,sig_g=var.ap.tar){
    if(k < 1) {
    stop("k must be larger than or equal to 1")
  }
    if(n_iter < 1) {
    stop("n_iter must be larger than or equal to 1")
    }
#      n_iter = n.iter
  ctr_accep =0
    dd=length(initial)

if(missing(log_psi)) {
      stop("log.target must be provided")
}
    if(missing(dens_f)) {
      stop("dens.base must be provided")
    }
    if(missing(samp_f)) {
      stop("samp.base must be provided")
    }
    if(missing(dens_g)) {
      stop("dens.ap.tar must be provided")
    }
    if(missing(samp_g)) {
      stop("samp.ap.tar must be provided")
    }
  if(!checkFuncArgs(log_psi, "x")) {
    stop("log.target must be a function with only one argument \"x\"")
  }
  if(!checkFuncArgs(dens_f, c("y", "x"))) {
    stop("dens.base must be a function with only two arguments \"y\" and \"x\"")
  }
      if(!checkFuncArgs(samp_f, "x")) {
    stop("samp.base must be a function with only one argument \"x\"")
  }
if(gaus){
    if(missing(mu_f)) {
      stop("mean.base must be provided when gaus is TRUE")
    }
    if(missing(sig_f)) {
      stop("var.base must be provided when gaus is TRUE")
    }
    if(missing(mu_g)) {
      stop("mean.ap.tar must be provided when gaus is TRUE")
    }
    if(missing(sig_g)) {
      stop("var.ap.tar must be provided when gaus is TRUE")
    }
}

  if(k!=length(a)){
    a=rep.int(1/k,k)
    warning("a must be a vector of length k")
  }
  if(eps<0 || eps>1) stop("eps must be a proper fraction")
if(gaus){
  if(length(mu_f(initial))!=dd){
    stop("mean.base must return a vector of same length as initial")
  }
if(any(length(sig_f(initial))!=dd^2,(dd==1)*(sig_f(initial)<0),(dd>1)*(!is.positive.definite(sig_f(initial))))){
   stop("var.base must be a positive definite matrix of dimension length(initial) times length(initial)")
  }
  if(length(mu_g(initial))!=k*dd){
     stop("mean.ap.tar must be $k$ vectors each of same length as that of initial")
    #mu_g=rep_len(mu_g,k*dd)
    #warning("mu_g ")
  }
    if(any(length(sig_g(initial))!=k*dd^2,(dd==1)*any(sig_g(initial)<0),(dd>1)*any(sapply(seq(1,k),function(ii) !is.positive.definite(sig_g(initial)[,((ii-1)*dd+1):(ii*dd)]))))){
    stop("var.ap.tar must be $k$ positive definite matrices each of dimension length(initial) times length(initial) combined by columns")
    }
  }
    samps = matrix(NA,nrow=dd,ncol=n_iter)
    curr = initial # Initial value
    eps = eps
    a=a/sum(a)
    if(!gaus){
        calc=thet(k,curr,imp,dens_f,dens_g,samp_f,samp_g)
    if(!ind){
        prod_c=calc[,1]
        theta_c=calc[,2]
        for (i in 1:n_iter) {
            proposed = as.vector(samp_phi(a,curr,prod_c,theta_c,eps,dens_f,dens_g,samp_f,samp_g))
            calc=thet(k,proposed,imp,dens_f,dens_g,samp_f,samp_g)
            prod_p=calc[,1]
            theta_p=calc[,2]
                                        #print((1+prod_p^2)/(1-prod_p^2))
            logr = log_psi(proposed)+log_phi(a,curr,proposed,prod_p,theta_p,eps,dens_f,dens_g)-log_psi(curr)-log_phi(a,proposed,curr,prod_c,theta_c,eps,dens_f,dens_g)
            if (logr >=0 || log(runif(1)) < logr) {
                curr = proposed
                prod_c=prod_p
                theta_c=theta_p
                ctr_accep = ctr_accep+1
            }
            samps[,i] = curr
        }
        return(list(samples=t(samps),acceptance.rate=ctr_accep/n_iter))
    }else{
        prod=calc[,1]
        theta=calc[,2]
        for (i in 1:n_iter) {
            proposed = as.vector(samp_phi(a,curr,prod,theta,eps,dens_f,dens_g,samp_f,samp_g))
                                        #print((1+prod_p^2)/(1-prod_p^2))
            logr = log_psi(proposed)+log_phi(a,curr,proposed,prod,theta,eps,dens_f,dens_g)-log_psi(curr)-log_phi(a,proposed,curr,prod,theta,eps,dens_f,dens_g)
            if (logr >=0 || log(runif(1)) < logr) {
                curr = proposed
                ctr_accep = ctr_accep+1
            }
            samps[,i] = curr
        }
        return(list(samples=t(samps),acceptance.rate=ctr_accep/n_iter))
    }
    }else{
  if(!ind){
     calc=matrix(unlist(lapply(seq(1,k),function(ii) bc(mu_f(curr),mu_g(curr)[seq((ii-1)*dd+1,ii*dd)],sig_f(curr),sig_g(curr)[,seq((ii-1)*dd+1,ii*dd)]))), ncol = 2, byrow = TRUE)
        prod_c=calc[,1]
        theta_c=calc[,2]
        for (i in 1:n_iter) {
            proposed = as.vector(samp_phi(a,curr,prod_c,theta_c,eps,dens_f,dens_g,samp_f,samp_g))
            calc=matrix(unlist(lapply(seq(1,k),function(ii) bc(mu_f(proposed),mu_g(proposed)[seq((ii-1)*dd+1,ii*dd)],sig_f(proposed),sig_g(proposed)[,seq((ii-1)*dd+1,ii*dd)]))), ncol = 2, byrow = TRUE)
            prod_p=calc[,1]
            theta_p=calc[,2]
                                        #print((1+prod_p^2)/(1-prod_p^2))
            logr = log_psi(proposed)+log_phi(a,curr,proposed,prod_p,theta_p,eps,dens_f,dens_g)-log_psi(curr)-log_phi(a,proposed,curr,prod_c,theta_c,eps,dens_f,dens_g)
            if (logr >=0 || log(runif(1)) < logr) {
                curr = proposed
                prod_c=prod_p
                theta_c=theta_p
                ctr_accep = ctr_accep+1
            }
            samps[,i] = curr
        }
        return(list(samples=t(samps),acceptance.rate=ctr_accep/n_iter))
    }else{
      calc=matrix(unlist(lapply(seq(1,k),function(ii) bc(mu_f(curr),mu_g(curr)[seq((ii-1)*dd+1,ii*dd)],sig_f(curr),sig_g(curr)[,seq((ii-1)*dd+1,ii*dd)]))), ncol = 2, byrow = TRUE)
        prod=calc[,1]
        theta=calc[,2]
        for (i in 1:n_iter) {
            proposed = as.vector(samp_phi(a,curr,prod,theta,eps,dens_f,dens_g,samp_f,samp_g))
                                        #print((1+prod_p^2)/(1-prod_p^2))
            logr = log_psi(proposed)+log_phi(a,curr,proposed,prod,theta,eps,dens_f,dens_g)-log_psi(curr)-log_phi(a,proposed,curr,prod,theta,eps,dens_f,dens_g)
            if (logr >=0 || log(runif(1)) < logr) {
                curr = proposed
                ctr_accep = ctr_accep+1
            }
            samps[,i] = curr
        }
        return(list(samples=t(samps),acceptance.rate=ctr_accep/n_iter))
    }
}
        }
