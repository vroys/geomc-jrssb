log_target_log_theta_3 <- function(theta_3,theta_3_alpha,theta_3_beta,S,X,beta,
                                     sigma_inv_U,sigma_U) {
  m<-log(theta_3)
  p <-
    -sum(log(diag(sigma_U)))-1/2*sum((sigma_inv_U%*%(S-X%*%beta))^2)-
    theta_3_alpha*m-theta_3_beta/theta_3
  return (p)
}