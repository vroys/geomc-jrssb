log_psi =function(beta){
  xbet=X%*%beta
  logp=ifelse(xbet<0,xbet-log1p(exp(xbet)),-log1p(exp(-xbet)))
  logq=ifelse(xbet<0,-log1p(exp(xbet)),-xbet-log1p(exp(-xbet)))
  return(sum(logp[y.obs==1])+sum(logq[y.obs==0]) -
           0.5 * sum(backsolve(chol.Q0,beta-mu0,transpose=T)^2))
}

dlog_psi=function(beta){
  xbet=as.numeric(X%*%beta)
  xi=exp(ifelse(xbet<0,xbet-log1p(exp(xbet)),-log1p(exp(-xbet))))
  return(t(X)%*%(y.obs-xi)-Q0inv%*%(beta-mu0))
}
#HMC
# ---- Potential energy U = - log posterior, and gradU = - grad log post ---
U <- function(beta) {
  -log_psi(beta)
}
gradU <- function(beta) {
  -dlog_psi(beta)
}

# ---- Leapfrog integrator ------------------------------------------------
leapfrog <- function(beta, rho, eps, L) {
  # beta, rho: vectors
  # eps: step size
  # L: number of steps
  rho <- rho - 0.5 * eps * gradU(beta)
  for (i in 1:L) {
    beta <- beta + eps * rho
    if (i != L) {
      rho <- rho - eps * gradU(beta)
    }
  }
  rho <- rho - 0.5 * eps * gradU(beta)
  list(beta = beta, rho = -rho)  # negate momentum at end (for reversibility)
}

# ---- Hamiltonian --------------------------------------------------------
hamiltonian <- function(beta, rho) {
  U(beta) + 0.5 * sum(rho * rho)   # kinetic with mass=I
}

# ---- Single HMC step ----------------------------------------------------
hmc_step <- function(beta_current, eps, L) {
  # sample momentum
  rho0 <- rnorm(length(beta_current))
  current_H <- hamiltonian(beta_current, rho0)
  
  lf <- leapfrog(beta_current, rho0, eps, L)
  beta_prop <- lf$beta
  rho_prop <- lf$rho
  
  proposed_H <- hamiltonian(beta_prop, rho_prop)
  
  log_accept_ratio <- -proposed_H + current_H
  if (is.nan(log_accept_ratio)) log_accept_ratio <- -Inf
  accept <- (log(runif(1)) < log_accept_ratio)
  if (accept) {
    list(beta = beta_prop, accept = TRUE, log_alpha = min(0, log_accept_ratio))
  } else {
    list(beta = beta_current, accept = FALSE, log_alpha = min(0, log_accept_ratio))
  }
}
# ---- HMC sampler with simple step-size---------
run_hmc <- function(n.iter = 5000,
                    eps = 0.01, L = 20,
                    beta_init = rep(0, d)) {
  samples <- matrix(NA_real_, nrow = length(beta_init), ncol = n.iter)
  beta <- beta_init
  
  # bookkeeping
  acc_count <- 0
  adapt_count <- 0
  sample_idx <- 0
  accept_hist <- logical(n.iter)
  
  for (iter in 1:n.iter) {
    step <- hmc_step(beta, eps, L)
    beta <- step$beta
    accept_hist[iter] <- step$accept
    if (step$accept) acc_count <- acc_count + 1
    samples[,iter] <- beta
    # optional progress
    # if (iter %% 500 == 0) {
    #   cat(sprintf("Iter %d / %d, acc rate so far = %.3f\n",
    #               iter, n.iter, mean(accept_hist[1:iter])))
    # }
  }
  
  overall_acc_rate <- mean(accept_hist)
  list(samples = t(samples),acceptance.rate = overall_acc_rate,accept_hist = accept_hist)
}
