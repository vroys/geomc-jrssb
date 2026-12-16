library(cubature)
library(mcmcse)
library(matrixcalc)
source('testglobal_functions.R')
##USE ind=FALSE if either f or g depends on x
##geom_mc=function(n_iterations,initial,eps,dens_f=dens_prop,dens_g=dens_aptarget,samp_f=samp_prop,samp_aptarget=samp_g,log_psi=log_target,ind=0)
##gaus=TRUE if both f and g are normal distributions
##imp[1]=FALSE  if numerical integration ow importance sampling,n.samp is no of samples in importance samp,
##samp.base=TRUE if samples from f is used ow from g
geom_mc=function(k,n_iterations,initial,eps,ind=FALSE,gaus=FALSE,imp=c(FALSE,n.samp=1000,samp.base=FALSE),a=rep(.5,k),mu_f=numeric(length(initial)),sig_f=1+numeric(length(initial)),mu_g=numeric(k*length(initial)),sig_g=1+numeric(k*length(initial))){
  n_iter = n_iterations
  ctr_accep =0
  dd=length(initial)
  if(k!=length(a)){
    a=rep.int(1/k,k)
    warning("a must be a vector of length k")
  }
  if(eps<0 || eps>1) stop("eps must be a proper fraction")
if(gaus){
  if(length(mu_f)!=dd){
    stop("mu_f and initial must be of length")
  }
if(any(length(sig_f)!=dd^2,(dd==1)*(sig_f<0),(dd>1)*(!is.positive.definite(sig_f)))){
   stop("sig_f must be a positive definite matrix of dimension length(initial) times length(initial)")
  }
  if(length(mu_g)!=k*dd){
    mu_g=rep_len(mu_g,k*dd)
    warning("mu_g must be $k$ vectors each of same length as that of initial")
  }
    if(any(length(sig_g)!=k*dd^2,(dd==1)*any(sig_g<0),(dd>1)*any(sapply(seq(1,k),function(ii) !is.positive.definite(sig_g[,((ii-1)*dd+1):(ii*dd)]))))){
    stop("sig_g must be $k$ positive definite matrices each of dimension length(initial) times length(initial) combined by columns")
    }
  }
    samps = matrix(NA,nrow=dd,ncol=n_iter)
    curr = initial # Initial value
    eps = eps
    a=a/sum(a)
    if(!gaus){
        calc=thet(k,curr,imp)
    if(!ind){
        prod_c=calc[,1]
        theta_c=calc[,2]
        for (i in 1:n_iter) {
            proposed = as.vector(samp_phi(a,curr,prod_c,theta_c,eps))
            calc=thet(k,proposed,imp)
            prod_p=calc[,1]
            theta_p=calc[,2]
                                        #print((1+prod_p^2)/(1-prod_p^2))
            logr = log_psi(proposed)+log_phi(a,curr,proposed,prod_p,theta_p,eps)-log_psi(curr)-log_phi(a,proposed,curr,prod_c,theta_c,eps)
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
            proposed = as.vector(samp_phi(a,curr,prod,theta,eps))
                                        #print((1+prod_p^2)/(1-prod_p^2))
            logr = log_psi(proposed)+log_phi(a,curr,proposed,prod,theta,eps)-log_psi(curr)-log_phi(a,proposed,curr,prod,theta,eps)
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
     calc=matrix(unlist(lapply(seq(1,k),function(ii) bc(curr,mu_g[seq((ii-1)*dd+1,ii*dd)],sig_f,sig_g[,seq((ii-1)*dd+1,ii*dd)]))), ncol = 2, byrow = TRUE)
        prod_c=calc[,1]
        theta_c=calc[,2]
        for (i in 1:n_iter) {
            proposed = as.vector(samp_phi(a,curr,prod_c,theta_c,eps))
            calc=matrix(unlist(lapply(seq(1,k),function(ii) bc(proposed,mu_g[seq((ii-1)*dd+1,ii*dd)],sig_f,sig_g[,seq((ii-1)*dd+1,ii*dd)]))), ncol = 2, byrow = TRUE)
            prod_p=calc[,1]
            theta_p=calc[,2]
                                        #print((1+prod_p^2)/(1-prod_p^2))
            logr = log_psi(proposed)+log_phi(a,curr,proposed,prod_p,theta_p,eps)-log_psi(curr)-log_phi(a,proposed,curr,prod_c,theta_c,eps)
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
      calc=matrix(unlist(lapply(seq(1,k),function(ii) bc(mu_f,mu_g[seq((ii-1)*dd+1,ii*dd)],sig_f,sig_g[,seq((ii-1)*dd+1,ii*dd)]))), ncol = 2, byrow = TRUE)
        prod=calc[,1]
        theta=calc[,2]
        for (i in 1:n_iter) {
            proposed = as.vector(samp_phi(a,curr,prod,theta,eps))
                                        #print((1+prod_p^2)/(1-prod_p^2))
            logr = log_psi(proposed)+log_phi(a,curr,proposed,prod,theta,eps)-log_psi(curr)-log_phi(a,proposed,curr,prod,theta,eps)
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
