log_target_log_theta_2 <- function(theta_2,theta_2_alpha,theta_2_beta,S,X,beta,
                                     sigma_inv_U,sigma_U) {
  v<-log(theta_2)
  p <-
    -sum(log(diag(sigma_U)))-1/2*sum((sigma_inv_U%*%(S-X%*%beta))^2)-
    theta_2_alpha*v-theta_2_beta/theta_2
  return (p)
}