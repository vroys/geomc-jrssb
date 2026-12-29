## Example 3 (mixture of normals): Table 1, Tables S1-S3 and Figure 4 (contour_chains.pdf).
##
## The results for the different dimensions and numbers of mixture components are obtained
## by changing the settings in the section 'mixture target' below:
##   * Table 1  (d = 2, two components, weights (0.5, 0.5)):  d <- 2,  use_three_component <- FALSE,
##                                                            mix.wt <- c(0.5, 0.5)
##   * Table S1 (d = 2, two components, weights (0.2, 0.8)):  d <- 2,  use_three_component <- FALSE,
##                                                            mix.wt <- c(0.2, 0.8)
##   * Table S2 (d = 20, three components, weights (1/3,1/3,1/3)): d <- 20, use_three_component <- TRUE,
##                                                            mix.wt <- c(1/3, 1/3, 1/3)
##   * Table S3 (d = 20, three components, weights (0.3,0.6,0.1)): d <- 20, use_three_component <- TRUE,
##                                                            mix.wt <- c(.3, .6, .1)
## together with the dimension-dependent scaling of the local proposals given in the section
## 'Proposal settings' and before 'Run the samplers':
##   * d = 2 : rw_sig <- 2 * diag(d)          and stepsize <- 2.2 (MALA), 1.5 (HMC)
##   * d = 20: rw_sig <- (1.5 / d) * diag(d)  and stepsize <- 1   (MALA), 0.45 (HMC)
## The contour plot (Figure 4) is produced at the end of this script for the d = 2 balanced case.
## Figure S6 is produced by proposalplots.R. pt.R contains the parallel tempering sampler.
## Run this script with the working directory set to this folder
## (example3-mixturemodel/), e.g. setwd("path/to/geomc-jrssb/example3-mixturemodel").

library(geommc)
library(mcmcse)
library(MASS)

source('../common/rw.R')
source('../common/mala.R')
source('../common/indmh.R')
source('../common/mixturemh.R')
source('pt.R')
source('hmc.R')
lse <- function(v) {
  m <- max(v)
  m + log(sum(exp(v - m)))
}

mode_label_k <- function(x, mix.wt, mus, Sigmas) {
  lv <- sapply(seq_along(mus), function(k) {
    log(mix.wt[k]) + geommc:::ldens_mvnormchol(x, mus[[k]], chol(Sigmas[[k]]))
  })
  which.max(lv)
}


run_and_time <- function(fun, ...) {
  ptm <- proc.time()
  out <- fun(...)
  out$time <- proc.time() - ptm
  out
}


chain_summary_k <- function(out, mix.wt, mus, Sigmas, burn = burn) {
  samps <- out$samples
  if (nrow(samps) <= burn) stop("burn is too large")
  
  ss <- samps[(burn + 1):nrow(samps), , drop = FALSE]
  labs <- apply(ss, 1, mode_label_k, mix.wt = mix.wt, mus = mus, Sigmas = Sigmas)
  
  K <- length(mix.wt)
  prop <- tabulate(labs, nbins = K) / length(labs)
  names(prop) <- paste0("mode", seq_len(K))
  
  ## ---- ESS ----
  ess_vals <- sapply(seq_len(ncol(samps)), function(j) ess(samps[, j]))
  
  ## ---- MSJD ----
  msjd <- mean(rowSums(diff(samps)^2))
  
  ## ---- TRUE MEAN ----
  true_mean <- Reduce(`+`, Map(function(w, mu) w * mu, mix.wt, mus))
  
  ## ---- ESTIMATED MEAN ----
  mean_est <- colMeans(samps)
  
  ## ---- Mean Error (Euclidean) ----
  mean_err <- sqrt(sum((mean_est - true_mean)^2))
  
  ## ---- MODE ENTROPY ----
  entropy <- -sum(prop * log(prop + 1e-15))
  
  ## ---- TARGET ENTROPY (IMPORTANT) ----
  target_entropy <- -sum(mix.wt * log(mix.wt))
  
  ## ---- ENTROPY ERROR ----
  entropy_err <- abs(entropy - target_entropy)
  
  ## ---- MODE PROPORTION ERROR (L1 distance) ----
  prop_err <- sum(abs(prop - mix.wt))
  
  ## ---- NORMALIZED MSJD (dimension-adjusted) ----
  d <- ncol(samps)
  msjd_norm <- msjd / d
  
  c(
    time_sec = as.numeric(out$time[["elapsed"]]),
    acceptance_rate = out$acceptance.rate,
    
    ## mixing diagnostics
    switches = sum(diff(labs) != 0L),
    max_run = max(rle(labs)$lengths),
    
    ## distributional diagnostics
    mode_entropy = entropy,
    entropy_error = entropy_err,
    prop_error = prop_err,
    
    ## mean estimation
    mean_error = mean_err,
    
    ## efficiency
    mess = multiESS(samps),
    msjd = msjd,
    msjd_norm = msjd_norm,
    
    ## ESS
    ess1 = ess_vals[1],
    ess2 = ess_vals[2],
    
    ## proportions
    prop_mode1 = ifelse(K >= 1, prop[1], NA_real_),
    prop_mode2 = ifelse(K >= 2, prop[2], NA_real_),
    prop_mode3 = ifelse(K >= 3, prop[3], NA_real_)
  )
}


## -----------------------------
## mixture target
## -----------------------------

#dimension
#d <- 20

d <- 2

## Option A: 3-component target
#use_three_component <- TRUE

# Option B: 2-component target
use_three_component <- FALSE

if (!use_three_component) {
  mu1 <- c(0, 0)
  mu2 <- c(10, 10)
  
  mus <- list(mu1, mu2)
  Sigmas <- list(diag(d), 2 * diag(d))
  cholS <- lapply(Sigmas, chol)
   mix.wt <- c(0.5, 0.5)
 mix.wt <- c(0.2, 0.8)
} else {
  ## Option B: 3-component target
  
  mu1 <- rep(0, d)
  mu2 <- rep(2, d)
  mu3 <- c(rep(-2, d/2), rep(2, d/2))
  mus <- list(mu1, mu2, mu3)
  
  Sigma1 <- diag(d)                   
  Sigma2 <- 2 * diag(d)                
  Sigma3 <- toeplitz(0.7^(0:(d-1)))   
  
  Sigmas <- list(Sigma1,Sigma2,Sigma3)
  #  Sigmas <- list(diag(d), diag(d), diag(d))
  cholS <- lapply(Sigmas, chol)
  
  ## equal weights or uneven weights
  #mix.wt <- c(1/3, 1/3, 1/3)
  mix.wt <- c(.3, .6, .1)
}

log.target <- function(y) {
  lv <- sapply(seq_along(mus), function(k) {
    log(mix.wt[k]) + geommc:::ldens_mvnormchol(y, mus[[k]], cholS[[k]])
  })
  lse(lv)
}

grad.log.target <- function(y) {
  lv <- sapply(seq_along(mus), function(k) {
    log(mix.wt[k]) + geommc:::ldens_mvnormchol(y, mus[[k]], cholS[[k]])
  })
  w <- exp(lv - lse(lv))
  
  g <- rep(0, length(y))
  for (k in seq_along(mus)) {
    g <- g + w[k] * as.vector(solve(Sigmas[[k]], mus[[k]] - y))
  }
  g
}

## -----------------------------
## Proposal settings
## -----------------------------
rw_sig <- 2 * diag(d)

#rw_sig <- (1.5 / d) * diag(d) 

## independent proposal centered near the middle of the modes
prop_mean <-  rep(0,d) #colMeans(do.call(rbind, mus))
prop_sig  <-  900*diag(d) #25 * diag(d)

## mixture MH: global + local proposal
p_ind <- 0.5



## -----------------------------
## Run the samplers
## -----------------------------
n.iter <- 100000
initial <- if (use_three_component) 1+numeric(d) else 5+numeric(d)


stepsize <- 2.2
#stepsize <- 1
set.seed(3)
res_rw <- run_and_time(rw_mc,
                       n.iter = n.iter,
                       initial = initial,
                       sig = rw_sig)

set.seed(3)
res_pt3 <- run_and_time(pt_mc, n.iter = n.iter, initial = initial,
                        sig = rw_sig, temps = c(1, 4, 16))

set.seed(3)
res_pt5 <- run_and_time(pt_mc, n.iter = n.iter, initial = initial,
                        sig = rw_sig, temps = c(1, 3, 9, 27, 81))

m10     <- 10
temps10 <- 16^((0:(m10 - 1)) / (m10 - 1))     # 1, 1.36, 1.85, ..., 16 (ratio 1.36)
set.seed(3)
res_pt10 <- run_and_time(pt_mc, n.iter = n.iter, initial = initial,
                         sig = rw_sig, temps = temps10)

set.seed(3)
res_ind <- run_and_time(ind_mc,
                        n.iter = n.iter,
                        initial = initial,
                        prop_mean = prop_mean,
                        prop_sig = prop_sig)


hmc_step_size <- 1.5        # d = 2;  use 0.45 for d = 20
set.seed(3)
res_hmc <- run_and_time(hmc_mc, n.iter = n.iter, initial = initial,
                        stepsize = hmc_step_size, L = 10,
                        log.target = log.target, grad.log.target = grad.log.target)

set.seed(3)
res_mala <- run_and_time(mala_mc,
                         n.iter = n.iter,
                         initial = initial,
                         stepsize = stepsize,
                         log.target = log.target,
                         grad.log.target = grad.log.target)


set.seed(3)
res_mix <- run_and_time(mixture_mh,
                        n.iter = n.iter,
                        initial = initial,
                        prop_mean = prop_mean,
                        prop_sig = prop_sig,
                        rw_sig = rw_sig,
                        p_ind = p_ind)
set.seed(3)
res_mix_pt1 <- run_and_time(mixture_mh,
                            n.iter = n.iter,
                            initial = initial,
                            prop_mean = prop_mean,
                            prop_sig = prop_sig,
                            rw_sig = rw_sig,
                            p_ind = 0.1)

set.seed(3)
res_mix_pt9 <- run_and_time(mixture_mh,
                            n.iter = n.iter,
                            initial = initial,
                            prop_mean = prop_mean,
                            prop_sig = prop_sig,
                            rw_sig = rw_sig,
                            p_ind = 0.9)

mean.ap.tar<-function(x) prop_mean
var.ap.tar<-function(x) prop_sig
mean.base<-function(x) x
var.base<-function(x) rw_sig
set.seed(3)
res_geomc2 <- run_and_time(
  geomc,
  logp = list(
    log.target = log.target,
    mean.base = mean.base,
    var.base = var.base,
    mean.ap.tar = mean.ap.tar,
    var.ap.tar = var.ap.tar
  ),
  n.iter = n.iter,
  initial = initial
)



mean.ap.tar<-function(x) do.call(c, mus)
var.ap.tar<-function(x) do.call(cbind, Sigmas)
mean.base<-function(x) x
var.base<-function(x) rw_sig
set.seed(3)
res_geomc1 <- run_and_time(
  geomc,
  logp = list(
    log.target = log.target,
    mean.base = mean.base,
    var.base = var.base,
    mean.ap.tar = mean.ap.tar,
    var.ap.tar = var.ap.tar
  ),
  n.iter = n.iter,
  initial = initial
)




## -----------------------------
## Summaries
## -----------------------------
burn <- 1000

sum_rw   <- chain_summary_k(res_rw,   mix.wt, mus, Sigmas, burn = burn)
sum_ind  <- chain_summary_k(res_ind,  mix.wt, mus, Sigmas, burn = burn)
sum_hmc <- chain_summary_k(res_hmc, mix.wt, mus, Sigmas, burn = burn)
sum_mala <- chain_summary_k(res_mala, mix.wt, mus, Sigmas, burn = burn)
sum_mix  <- chain_summary_k(res_mix,  mix.wt, mus, Sigmas, burn = burn)
sum_mix_pt1  <- chain_summary_k(res_mix_pt1,  mix.wt, mus, Sigmas, burn = burn)
sum_mix_pt9  <- chain_summary_k(res_mix_pt9,  mix.wt, mus, Sigmas, burn = burn)
sum_geomc1  <- chain_summary_k(res_geomc1,  mix.wt, mus, Sigmas, burn = burn)
sum_geomc2  <- chain_summary_k(res_geomc2,  mix.wt, mus, Sigmas, burn = burn)
sum_pt3 <- chain_summary_k(res_pt3, mix.wt, mus, Sigmas, burn = burn)
sum_pt5 <- chain_summary_k(res_pt5, mix.wt, mus, Sigmas, burn = burn)

sum_pt10 <- chain_summary_k(res_pt10, mix.wt, mus, Sigmas, burn = burn)

summary_table <- rbind(
  RW_MH = sum_rw,
  IND_MH = sum_ind,
  HMC = sum_hmc,
  MALA = sum_mala,
  MIXTURE_MH = sum_mix,
  MIXTURE_MH_pt1 = sum_mix_pt1,
  MIXTURE_MH_pt9 = sum_mix_pt9,
  PT3 = sum_pt3,
  PT5= sum_pt5,
  PT10 = sum_pt10,
  GEOMC1 = sum_geomc1,
  GEOMC2 = sum_geomc2
)

print(round(summary_table, 4))



## ------------------------------------------------------------
## Contour plot of target + MCMC trajectory
## ------------------------------------------------------------
plot_chain_contour <- function(out, log.target, mus = NULL,
                               xlim = NULL, ylim = NULL,
                               ngrid = 200, nshow = 100,
                               main = "",
                               prop_mean = NULL, prop_sig = NULL) {
  samps <- out$samples
  if (nrow(samps) == 0) stop("No samples found in out$samples")
  
  nshow <- min(nshow, nrow(samps))
  samps <- samps[seq_len(nshow), , drop = FALSE]
  
  if (is.null(xlim) || is.null(ylim)) {
    if (!is.null(mus)) {
      mu_mat <- do.call(rbind, mus)
      pad <- 4
      if (is.null(xlim)) xlim <- range(mu_mat[, 1]) + c(-pad, pad)
      if (is.null(ylim)) ylim <- range(mu_mat[, 2]) + c(-pad, pad)
    } else {
      if (is.null(xlim)) xlim <- range(samps[, 1]) + c(-2, 2)
      if (is.null(ylim)) ylim <- range(samps[, 2]) + c(-2, 2)
    }
  }
  
  xg <- seq(xlim[1], xlim[2], length.out = ngrid)
  yg <- seq(ylim[1], ylim[2], length.out = ngrid)
  
  z <- outer(
    xg, yg,
    Vectorize(function(x, y) exp(log.target(c(x, y))))
  )
  z <- z / max(z)
  
  contour(
    xg, yg, z,
    nlevels = 12,
    drawlabels = FALSE,
    col = "steelblue",
    lwd = 1,
    xlab = "coordinate 1",
    ylab = "coordinate 2",
    main = main
  )
  
  ## Optional: dotted proposal contours
  if (!is.null(prop_mean) && !is.null(prop_sig)) {
    cholP <- chol(prop_sig)
    zq <- outer(
      xg, yg,
      Vectorize(function(x, y) {
        geommc:::ldens_mvnormchol(c(x, y), prop_mean, cholP)
      })
    )
    zq <- exp(zq - max(zq))
    contour(
      xg, yg, zq,
      nlevels = 8,
      drawlabels = FALSE,
      add = TRUE,
      col = "gray50",
      lty = 3,
      lwd = 1
    )
  }
  
  ## Trajectory
  lines(samps[, 1], samps[, 2], col = "gray25", lwd = 1)
  
  ## Starting point
  points(samps[1, 1], samps[1, 2], pch = 19, col = "black", cex = 1.1)
  
  ## Red dots sized by consecutive repeats
  keys <- apply(samps, 1, function(z) paste(signif(z, 12), collapse = "|"))
  rr <- rle(keys)
  ends <- cumsum(rr$lengths)
  pts <- samps[ends, , drop = FALSE]
  cex_vals <- pmin(5, 0.5 + 0.45 * sqrt(rr$lengths))
  points(pts[, 1], pts[, 2], pch = 16, col = "red", cex = cex_vals)
  
  ## Optional: mark mixture component means
  if (!is.null(mus)) {
    mu_mat <- do.call(rbind, mus)
    points(mu_mat[, 1], mu_mat[, 2], pch = 4, lwd = 2, col = "black", cex = 1.2)
  }
}

burn <- 1
nshow <- 500

xlim <- c(-8, 14)
ylim <- c(-8, 14)

par(mfrow = c(2, 2), mar = c(3, 3, 2, 1))

pdf("contour_chains.pdf", width = 8, height = 3)

par(mfrow = c(1, 4),    
    mar = c(2, 2, 2, 1), 
    oma = c(0, 0, 2, 0))

plot_chain_contour(
  list(samples = res_rw$samples[(burn + 1):(burn + nshow), , drop = FALSE]),
  log.target = log.target,
  mus = mus,
  xlim = xlim, ylim = ylim
)
plot_chain_contour(
  list(samples = res_mala$samples[(burn + 1):(burn + nshow), , drop = FALSE]),
  log.target = log.target,
  mus = mus,
  xlim = xlim, ylim = ylim
)

plot_chain_contour(
  list(samples = res_ind$samples[(burn + 1):(burn + nshow), , drop = FALSE]),
  log.target = log.target,
  mus = mus,
  xlim = xlim, ylim = ylim
)
plot_chain_contour(
  list(samples = res_geomc1$samples[(burn + 1):(burn + nshow), , drop = FALSE]),
  log.target = log.target,
  mus = mus,
  xlim = xlim, ylim = ylim
)

dev.off()
