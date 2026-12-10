#############################################
##Random walk Metrop with normal(x, prop_sig) proposal, log.target denotes the log target density
rw_mc=function(n.iter,initial,sig=2.4){
    n_iter = n.iter
    ctr_accep =0
    d=length(initial)
    samps = matrix(NA,nrow=n_iter,ncol=d)
    curr = initial # Initial value
    chol.sig=chol(sig)
    log.tar.curr=log.target(curr)
    ptm <- proc.time()
for (i in 1:n_iter) {
  proposed = curr+crossprod(chol.sig,rnorm(d)) #rmvnorm(1, curr, sig)
  log.tar.prop=log.target(proposed)
logr = log.tar.prop-log.tar.curr
if (logr >=0 || log(runif(1)) < logr){
  curr = proposed
  log.tar.curr=log.tar.prop
  ctr_accep = ctr_accep+1
}
samps[i,] = curr
}
    return(list(samples=samps,acceptance.rate=ctr_accep/n_iter,time=proc.time()-ptm))
}
