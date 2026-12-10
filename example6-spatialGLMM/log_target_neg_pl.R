log_target_neg <- function(S,sigma_inv_U,X,beta,Y_true) {
  p <- -sum(S * Y_true - exp(S)) +0.5 * sum((sigma_inv_U%*%(S-X%*%beta))^2)
  return (p)
}
