mala_mc <- function(n.iter, initial, stepsize = 0.5,
                    log.target, grad.log.target) {
  n_iter <- as.integer(n.iter)
  d <- length(initial)
  
  samps <- matrix(NA_real_, nrow = n_iter, ncol = d)
  curr <- initial
  log.tar.curr <- log.target(curr)
  ctr_accep <- 0L
  
  ptm <- proc.time()
  
  for (i in seq_len(n_iter)) {
    g_curr <- grad.log.target(curr)
    mean_fwd <- curr + 0.5 * stepsize^2 * g_curr
    proposed <- mean_fwd + stepsize * rnorm(d)
    
    log.tar.prop <- log.target(proposed)
    g_prop <- grad.log.target(proposed)
    mean_rev <- proposed + 0.5 * stepsize^2 * g_prop
    
    logq_fwd <- sum(dnorm(proposed, mean = mean_fwd, sd = stepsize, log = TRUE))
    logq_rev <- sum(dnorm(curr, mean = mean_rev, sd = stepsize, log = TRUE))
    
    logr <- log.tar.prop + logq_rev - log.tar.curr - logq_fwd
    
    if (logr >= 0 || log(runif(1)) < logr) {
      curr <- proposed
      log.tar.curr <- log.tar.prop
      ctr_accep <- ctr_accep + 1L
    }
    
    samps[i, ] <- curr
  }
  
  list(
    samples = samps,
    acceptance.rate = ctr_accep / n_iter,
    time = proc.time() - ptm
  )
}