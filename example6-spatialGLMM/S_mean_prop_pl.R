###proposed distribution mean for S
S_mean_prop <- function(S,h,X,beta,sigma_inv) {
  delog1 <- dlog_target(s=S, y=Y_true, X=X,beta=beta, sigma_inv=sigma_inv)
  mean <- S + h / 2 * delog1
  return(mean)
}
