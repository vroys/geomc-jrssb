## Hamiltonian Monte Carlo (identity mass matrix) for the mixture example (Example 3).
## It uses the functions log.target and grad.log.target defined in globalvslocal.R,
## which are passed as arguments.

# ---- Leapfrog integrator ------------------------------------------------
# potential energy U = -log.target, so -grad U = grad.log.target
leapfrog <- function(x, rho, eps, L, grad.log.target) {
  rho <- rho + 0.5 * eps * grad.log.target(x)
  for (i in 1:L) {
    x <- x + eps * rho
    if (i != L) rho <- rho + eps * grad.log.target(x)
  }
  rho <- rho + 0.5 * eps * grad.log.target(x)
  list(x = x, rho = -rho)  # negate momentum at end (for reversibility)
}

# ---- Hamiltonian (kinetic energy with mass matrix I) --------------------
hamiltonian <- function(x, rho, log.target) {
  -log.target(x) + 0.5 * sum(rho * rho)
}

# ---- Single HMC step ----------------------------------------------------
hmc_step <- function(x_current, eps, L, log.target, grad.log.target) {
  rho0 <- rnorm(length(x_current))
  current_H <- hamiltonian(x_current, rho0, log.target)
  lf <- leapfrog(x_current, rho0, eps, L, grad.log.target)
  proposed_H <- hamiltonian(lf$x, lf$rho, log.target)
  log_accept_ratio <- -proposed_H + current_H
  if (is.nan(log_accept_ratio)) log_accept_ratio <- -Inf
  if (log(runif(1)) < log_accept_ratio) list(x = lf$x, accept = TRUE)
  else list(x = x_current, accept = FALSE)
}

# ---- HMC sampler --------------------------------------------------------
hmc_mc <- function(n.iter, initial, stepsize = 0.1, L = 10,
                   log.target, grad.log.target) {
  samps <- matrix(NA_real_, nrow = n.iter, ncol = length(initial))
  x <- initial
  ctr_accep <- 0
  ptm <- proc.time()
  for (iter in 1:n.iter) {
    step <- hmc_step(x, stepsize, L, log.target, grad.log.target)
    x <- step$x
    if (step$accept) ctr_accep <- ctr_accep + 1
    samps[iter, ] <- x
  }
  list(samples = samps, acceptance.rate = ctr_accep / n.iter, time = proc.time() - ptm)
}
