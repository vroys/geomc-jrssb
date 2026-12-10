log_dens_mvn <- function(S, S_mean_prop_p, h,G_inv_U){  
  f<-sum(log(diag(G_inv_U)))-
    0.5*sum((G_inv_U%*%(S-S_mean_prop_p))^2)/h  
  return(f)
  }
