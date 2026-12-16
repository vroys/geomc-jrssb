#############################################
##MALA with normal(x, prop_sig) proposal, log_psi denotes the log target density

###mean for proposal distribution
mmalamean_prop <- function(beta,h,ginvb){
  trdtm=rowSums(sapply(seq(1,d), function(j)
  {
    aa=ginvb%*%negd3log_psi(beta,j)%*%ginvb
    return(aa[,j])
  }))
  tr.vec=sapply(seq(1,d), function(j) sum(diag(ginvb%*%negd3log_psi(beta,j))))
  frdtm=rowSums(ginvb%*%diag(tr.vec))
  return(beta + h*ginvb%*%dlog_psi(beta)/2-h*trdtm+h*frdtm/2)
}

mmala_mc=function(n_iterations,initial,h){
    n_iter = n_iterations
    ctr_accep =0
    dd=length(initial)
    samps = matrix(NA,nrow=d,ncol=n_iter)
    curr = initial # Initial value
    ginvb.curr=invnegd2log_psi(initial)
    curr.mean=mmalamean_prop(curr,h,ginvb.curr)
    chol.sig=chol(h*ginvb.curr)
    for (i in 1:n_iter) {
      proposed = curr.mean+ c(crossprod(chol.sig,rnorm(d))) #rmvnorm(1, curr, sig)
      ginvb.prop=invnegd2log_psi(proposed)
  prop.mean=mmalamean_prop(proposed,h,ginvb.prop)
logr = log_psi(proposed)+geommc:::ldens_mvnorm(curr,prop.mean,h*ginvb.prop)-log_psi(curr)-geommc:::ldens_mvnorm(proposed,curr.mean,h*ginvb.curr)
if (logr >=0 || log(runif(1)) < logr){
  curr = proposed
  curr.mean=prop.mean
  ginvb.curr=ginvb.prop
  chol.sig=chol(h*ginvb.curr)
  ctr_accep = ctr_accep+1
}
samps[,i] = curr
}
    return(list(samples=t(samps),acceptance.rate=ctr_accep/n_iter))
}

