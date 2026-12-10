## Parallel tempering (Geyer, Handbook of MCMC, Ch. 11)
## tempered densities psi_i(x) propto exp(-q(x)/tau_i) = psi(x)^(1/tau_i),
## q(x) = -log.target(x),  tau_1 = 1 < tau_2 < ... < tau_m.
## Each iteration: with prob 1/2 a within-component update, otherwise a swap.
##  - within: choose i uniformly from 1..m, normal random-walk Metropolis
##            update of x_i targeting psi_i
##  - swap:   choose i uniformly from 1..m, j uniformly from the neighbors
##            of i ({i-1, i+1} within 1..m), propose exchanging x_i and x_j
## The samples returned are those of the cold chain x_1 (tau_1 = 1).
pt_mc=function(n.iter,initial,sig=2*diag(length(initial)),temps=c(1,4,16)){
  n_iter = n.iter
  m = length(temps)
  if (temps[1] != 1) stop("temps[1] must be 1 (the target)")
  d = length(initial)
  samps = matrix(NA,nrow=n_iter,ncol=d)
  ## sig: one covariance matrix for all temperatures, or a list of m matrices
  if (!is.list(sig)) sig = rep(list(sig), m)
  chol.sig = lapply(sig, chol)
  ## current states of the m chains (row i = x_i) and their log.target values
  curr = matrix(rep(initial, each = m), nrow = m, ncol = d)
  log.tar.curr = rep(log.target(initial), m)
  ctr_accep = 0                       # accepted moves (within or swap) of any kind
  ctr_accep_cold = 0                  # moves that changed the cold chain x_1
  n_within = numeric(m); acc_within = numeric(m)   # per temperature
  n_swap = numeric(m-1); acc_swap = numeric(m-1)   # per neighbor pair (i, i+1)
  ptm <- proc.time()
  for (it in 1:n_iter) {
    if (runif(1) < 0.5) {
      ## ---------- within-component update ----------
      i = sample.int(m, 1)
      proposed = curr[i, ] + drop(crossprod(chol.sig[[i]], rnorm(d)))
      log.tar.prop = log.target(proposed)
      logr = (log.tar.prop - log.tar.curr[i]) / temps[i]
      n_within[i] = n_within[i] + 1
      if (logr >= 0 || log(runif(1)) < logr) {
        curr[i, ] = proposed
        log.tar.curr[i] = log.tar.prop
        ctr_accep = ctr_accep + 1
        acc_within[i] = acc_within[i] + 1
        if (i == 1) ctr_accep_cold = ctr_accep_cold + 1
      }
    } else {
      ## ---------- swap update ----------
      i = sample.int(m, 1)
      nbrs = c(i - 1, i + 1); nbrs = nbrs[nbrs >= 1 & nbrs <= m]
      j = if (length(nbrs) == 1) nbrs else sample(nbrs, 1)
      ## psi_i(x_j) psi_j(x_i) / (psi_i(x_i) psi_j(x_j)); the pair {i,j} is chosen with
      ## the same probability in both directions, so no proposal correction is needed
      logr = (log.tar.curr[j] - log.tar.curr[i]) / temps[i] +
        (log.tar.curr[i] - log.tar.curr[j]) / temps[j]
      pr = min(i, j)
      n_swap[pr] = n_swap[pr] + 1
      if (logr >= 0 || log(runif(1)) < logr) {
        tmp = curr[i, ]; curr[i, ] = curr[j, ]; curr[j, ] = tmp
        tmp = log.tar.curr[i]; log.tar.curr[i] = log.tar.curr[j]; log.tar.curr[j] = tmp
        ctr_accep = ctr_accep + 1
        acc_swap[pr] = acc_swap[pr] + 1
        if (pr == 1) ctr_accep_cold = ctr_accep_cold + 1
      }
    }
    samps[it,] = curr[1, ]
  }
  return(list(samples=samps,
              acceptance.rate=ctr_accep/n_iter,
              acceptance.rate.cold=ctr_accep_cold/n_iter,
              within.acceptance=acc_within/pmax(n_within,1),
              swap.acceptance=acc_swap/pmax(n_swap,1),
              temps=temps,
              time=proc.time()-ptm))
}
