S_var_prop_mmala <- function(S,sigma_inv) {
  fs <- diag(c(exp(S)))+ sigma_inv
    G_inv_U <- chol(fs)
    G <- chol2inv(G_inv_U)
  var <- h*G
  return(var)
}
