## ---- Mixture MH (RW + Independent) ----
## At each step, with probability p_ind use the independent global proposal, and 
## with probability (1 - p_ind) use the random walk proposal.
## The MH ratio must account for the mixture proposal density.
mixture_mh <- function(n.iter, initial,
                       prop_mean, prop_sig,
                       rw_sig,
                       p_ind = 0.5) {
  d <- length(initial)
  samps <- matrix(NA, nrow = n.iter, ncol = d)
  curr <- initial
  chol.ind <- chol(prop_sig)
  chol.rw   <- chol(rw_sig)
  log.tar.curr <- log.target(curr)
  ctr_accep <- 0
  
  ## log of mixture proposal density q(x | curr)
  log_q <- function(x, from) {
    ## independent part: a normal
    lq_ind <- geommc:::ldens_mvnormchol(x, prop_mean, chol.ind)
    ## random walk part: centred at 'from'
    lq_rw <- geommc:::ldens_mvnormchol(x, from, chol.rw)
    ## mixture
    m2 <- max(lq_ind, lq_rw)
    log(p_ind * exp(lq_ind - m2) + (1 - p_ind) * exp(lq_rw - m2)) + m2
  }
  
  ptm=proc.time()
  for (i in 1:n.iter) {
    ## Draw from mixture proposal
    if (runif(1) < p_ind) {
      proposed <- prop_mean + c(crossprod(chol.ind, rnorm(d)))
    } else {
      proposed <- curr + c(crossprod(chol.rw, rnorm(d)))
    }
    
    log.tar.prop <- log.target(proposed)
    ## MH ratio with mixture proposal
    logr <- log.tar.prop + log_q(curr, proposed) -
      log.tar.curr  - log_q(proposed, curr)
    
    if (logr >= 0 || log(runif(1)) < logr) {
      curr <- proposed
      log.tar.curr <- log.tar.prop
      ctr_accep <- ctr_accep + 1
    }
    samps[i, ] <- curr
  }
  time.taken=proc.time()-ptm
  list(samples = samps, acceptance.rate = ctr_accep / n.iter, time = time.taken)
}