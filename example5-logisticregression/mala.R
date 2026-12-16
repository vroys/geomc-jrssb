#############################################
##MALA with normal(mean_prop, hI) proposal, log_psi denotes the log target density

###mean for proposal distribution
mean_prop <- function(beta,h){
  return(beta + h*dlog_psi(beta)/2)
}

mala_mc=function(n_iterations,initial,h){
    n_iter = n_iterations
    ctr_accep =0
    dd=length(initial)
    samps = matrix(NA,nrow=d,ncol=n_iter)
    curr = initial # Initial value
    sq.h=sqrt(h)
    prop.var=h*diag(dd)
    curr.mean=mean_prop(curr,h)
    for (i in 1:n_iter) {
  proposed = curr.mean+sq.h*rnorm(dd) #rmvnorm(1, curr, sig)
  prop.mean=mean_prop(proposed,h)
logr = log_psi(proposed)+geommc:::ldens_mvnorm(curr,prop.mean,prop.var)-log_psi(curr)-geommc:::ldens_mvnorm(proposed,curr.mean,prop.var)
if (logr >=0 || log(runif(1)) < logr){
  curr = proposed
  curr.mean=prop.mean
  ctr_accep = ctr_accep+1
}
samps[,i] = curr
}
    return(list(samples=t(samps),acceptance.rate=ctr_accep/n_iter))
}
