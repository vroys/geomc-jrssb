S_mean_prop_mmala <- function(S,G){
    delog1<-dlog_target(S, Y_true, X,beta, sigma_inv)
  delog3<--exp(S)
  mean <- S + 0.5*h*G %*% delog1 -h*0.5*G%*%(delog3*diag(G))
  return(mean)
}
