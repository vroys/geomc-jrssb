dlog_target <- function(s, y, X,beta, sigma_inv) {
  f <- y -  exp(s) - sigma_inv%*%(s-X%*%beta)
  return (f)
}
