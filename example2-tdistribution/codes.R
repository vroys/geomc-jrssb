## Example 2 (Cauchy target): Figures S4 and S5 (autocorrelation plots) and Figure 3
## (proposal densities). The geometric chains with estimated Bhattacharyya coefficients
## (gaus = FALSE) are run by geomc() of geommc (>= 1.4.0), which implements Algorithm 2.
## Run this script with the working directory set to this folder
## (example2-tdistribution/), e.g. setwd("path/to/geomc-jrssb/example2-tdistribution").

library(geommc)
source('../common/rw.R')
source('../common/indmh.R')

###############Example 2
log.target = function(y) dcauchy(y,log=TRUE)

######################################################
## MH RW sampler for cauchy \psi = cauchy(0,1), f= N(0,1)
######################################################
n.iter=10000
set.seed(3)
result=rw_mc(n.iter = 10000,initial=-1,sig=1)
samps=result$samples
result$acceptance.rate

 pdf("cauchyrwnormnew.pdf",onefile=FALSE,
 width=2, height=2.8, pointsize=10)
lagmax=30
aa=acf(samps[,1],lag.max=lagmax,plot=FALSE)
plot(c(0,lagmax),c(-0.01,1),type="n",xlab="(a)",ylab="",main="")
lines(aa$lag,aa$acf,lty=1)
abline(h=0)
dev.off()


######################################################
## MH RW sampler for cauchy \psi = cauchy(0,1), f= t_2
######################################################

current = -1 # Initial value
samps = rep(NA,n.iter)
ctr_accep =0
set.seed(3)
for (i in 1:n.iter) {
    proposed = current + rt(1, df=2)
logr = log.target(proposed)-log.target(current)
if (logr >=0 || log(runif(1)) < logr) {current = proposed; ctr_accep = ctr_accep+1}
samps[i] = current
}

ctr_accep/n.iter # acceptance rate

 pdf("cauchyrwt2new.pdf",onefile=FALSE,
 width=2, height=2.8, pointsize=10)
lagmax=30
plot(c(0,lagmax),c(-0.01,1),type="n",xlab="(b)",ylab="",main="")
lines(acf(samps,lag.max=lagmax,plot=F)$lag,acf(samps,lag.max=lagmax,plot=F)$acf,lty=1)
abline(h=0)
dev.off()

######################################################
## indep geometric MH sampler for cauchy
###f=t_2; k=1; g=cauchy(0,1)=\psi
######################################################

dens.base=function(y,x) dt(y, df=2)
samp.base=function(x) rt(1, df=2)
dens.ap.tar=function(y,x) dcauchy(y)
samp.ap.tar=function(x,kk=1) rcauchy(1)

samps = geomc(logp=list(log.target=log.target,dens.base=dens.base,samp.base=samp.base,dens.ap.tar=dens.ap.tar,samp.ap.tar=samp.ap.tar),initial=-1,n.iter=n.iter,eps=0.5,gaus=FALSE,ind=TRUE,imp = list(enabled = TRUE, n.samp = 1000, samp.base = TRUE))
 pdf("cauchymmht2epspt5new.pdf",onefile=FALSE,
 width=2, height=2.8, pointsize=10)
lagmax=30
aa=acf(samps$samples[,1],lag.max=lagmax,plot=FALSE)
plot(c(0,lagmax),c(-0.01,1),type="n",xlab="(c)",ylab="",main="")
lines(aa$lag,aa$acf,lty=1)
abline(h=0)
dev.off()


######################################################
## geometric MH sampler for cauchy
###f=N(x,1); k=1; g=cauchy(0,1)=\pi
######################################################

dens.base   <- function(y, x) dnorm(y, mean = x, sd = 1)
samp.base   <- function(x) x + rnorm(1)
dens.ap.tar <- function(y, x) dcauchy(y)
samp.ap.tar <- function(x, kk = 1) rcauchy(1)

samps <- geomc(logp = list(log.target = log.target,
                                 dens.base = dens.base, samp.base = samp.base,
                                 dens.ap.tar = dens.ap.tar, samp.ap.tar = samp.ap.tar),
                     initial = -1, n.iter = n.iter, eps = 0.5, gaus=FALSE, ind = FALSE,
                     imp = list(enabled = TRUE, n.samp = 1000, samp.base = TRUE))



 pdf("cauchymmhnormacfepspt5new.pdf",onefile=FALSE,
 width=2, height=2.8, pointsize=10)
lagmax=30
aa=acf(samps$samples[,1],lag.max=lagmax,plot=FALSE)
plot(c(0,lagmax),c(-0.01,1),type="n",xlab="(d)",ylab="",main="")
lines(aa$lag,aa$acf,lty=1)
abline(h=0)
dev.off()

######################################################
## indep geometric MH sampler for cauchy
###f=t_2; k=1; g=N(0, 900)
######################################################
dens.base=function(y,x) dt(y, df=2)
samp.base=function(x) rt(1, df=2)
dens.ap.tar=function(y,x) dnorm(y, sd=30)
samp.ap.tar=function(x,kk=1) 30*rnorm(1)
samps = geomc(logp=list(log.target=log.target,dens.base=dens.base,samp.base=samp.base,dens.ap.tar=dens.ap.tar,samp.ap.tar=samp.ap.tar),initial=-1,n.iter=n.iter,eps=0.5,gaus=FALSE,ind=TRUE,imp = list(enabled = TRUE, n.samp = 1000, samp.base = TRUE))

 pdf("cauchymmht2epspt5gdiffuse.pdf",onefile=FALSE,
 width=2, height=2.8, pointsize=10)
lagmax=30
aa=acf(samps$samples[,1],lag.max=lagmax,plot=FALSE)
plot(c(0,lagmax),c(-0.01,1),type="n",xlab="(a)",ylab="",main="")
lines(aa$lag,aa$acf,lty=1)
abline(h=0)
dev.off()
######################################################
## geometric MH sampler for cauchy
###f=N(x,1); k=1; g=N(0, 900)
######################################################
dens.base=function(y,x) dnorm(y, mean=x,sd=1)
mean.base= function(x) x
var.base= function(x) 1
samp.base=function(x) x +rnorm(1)
dens.ap.tar=function(y,x) dnorm(y, sd=30)
samp.ap.tar=function(x,kk=1) 30*rnorm(1)
mean.ap.tar= function(x) 0
var.ap.tar= function(x) 900

samps = geomc(logp=list(log.target=log.target,mean.base=mean.base,var.base=var.base,dens.base=dens.base,samp.base=samp.base,mean.ap.tar=mean.ap.tar,var.ap.tar=var.ap.tar,dens.ap.tar=dens.ap.tar,samp.ap.tar=samp.ap.tar),initial=-1,n.iter=n.iter,eps=0.5,ind=FALSE,gaus=TRUE)

 pdf("cauchymmhnormacfepspt5gdifuse.pdf",onefile=FALSE,
 width=2, height=2.8, pointsize=10)
lagmax=30
aa=acf(samps$samples[,1],lag.max=lagmax,plot=FALSE)
plot(c(0,lagmax),c(-0.01,1),type="n",xlab="(b)",ylab="",main="")
lines(aa$lag,aa$acf,lty=1)
abline(h=0)
dev.off()
#########################
##Plots of proposal for varying epsilon and varying current value
gaussian_pdf <- function(x, mu, sigma) {
  (1 / (sqrt(2 * pi) * sigma)) * exp(-0.5 * ((x - mu) / sigma)^2)
}


#eta
eta <-function(f, g,theta) {
  (sqrt(g) - cos(theta)*sqrt(f)) /sin(theta)
}

proposal <- function(f, g, eps,mu1,sigma1) {
  theta<-acos(pmin(pmax(integrate(function(x) sqrt(dcauchy(x)*dnorm((x-mu1)/sigma1)/sigma1), -Inf, Inf)$value,0),1.0))
  cos(eps* theta)^2 * f + sin(eps * theta)^2*eta(f,g,theta)^2
}

x <- seq(-10, 10, length.out = 10000)


# Define f and g

mu1 <- 2 #current value of the chain
sigma1 <- 1


f <- gaussian_pdf(x, mu1, sigma1)
g <- dcauchy(x)

eps_values <- c(0.01, 0.5, 0.99)
proposal_colors <- c("darkgreen", "purple", "orange")  # distinct from f and g
proposal_lty <- c(3, 4, 5)  # different from f (2) and g (1)

# Compute all proposal curves
proposal_list <- lapply(eps_values, function(eps) proposal(f, g, eps, mu1, sigma1))

pdf("cauchypropwithepsx2.pdf", width = 3.6, height = 3.4)
plot(NA, NA, type = "n", xlim = c(-10, 10), ylim = c(0, max(c(f, g, unlist(proposal_list)))),
     ylab = "", xlab = "", main = "")

# Plot f and g
lines(x, g, col = "red", lty = 1, lwd = 2)    # g solid red
lines(x, f, col = "blue", lty = 2, lwd = 2)   # f dashed blue

# Add proposal curves for each eps
for (i in seq_along(eps_values)) {
  lines(x, proposal_list[[i]], col = proposal_colors[i], lty = proposal_lty[i], lwd = 1.5)
}

# Legend
legend("topleft",
       legend = c(expression(g),  # or replace it with expression(psi)
                  expression(f),    # f remains as is
                  lapply(eps_values, function(eps) bquote(bar(phi)[.(eps)]))), # phi_eps
       col = c("red", "blue", proposal_colors),
       lty = c(1, 2, proposal_lty),
       lwd = c(2, 2, rep(1.5, length(eps_values))),
       bty = "n")

dev.off()

# Define f and g

mu1 <- 7 #current value of the chain
sigma1 <- 1


f <- gaussian_pdf(x, mu1, sigma1)
g <- dcauchy(x)

eps_values <- c(0.01, 0.5, 0.99)
proposal_colors <- c("darkgreen", "purple", "orange")  # distinct from f and g
proposal_lty <- c(3, 4, 5)  # different from f (2) and g (1)

# Compute all proposal curves
proposal_list <- lapply(eps_values, function(eps) proposal(f, g, eps, mu1, sigma1))

pdf("cauchypropwithepsx7.pdf", width = 3.6, height = 3.4)
plot(NA, NA, type = "n", xlim = c(-10, 10), ylim = c(0, max(c(f, g, unlist(proposal_list)))),
     ylab = "", xlab = "", main = "")

# Plot f and g
lines(x, g, col = "red", lty = 1, lwd = 2)    # g solid red
lines(x, f, col = "blue", lty = 2, lwd = 2)   # f dashed blue

# Add proposal curves for each eps
for (i in seq_along(eps_values)) {
  lines(x, proposal_list[[i]], col = proposal_colors[i], lty = proposal_lty[i], lwd = 1.5)
}

# Legend
legend("topleft",
       legend = c(expression(g),  # or replace it with expression(psi)
                  expression(f),    # f remains as is
                  lapply(eps_values, function(eps) bquote(bar(phi)[.(eps)]))), # phi_eps
       col = c("red", "blue", proposal_colors),
       lty = c(1, 2, proposal_lty),
       lwd = c(2, 2, rep(1.5, length(eps_values))),
       bty = "n")

dev.off()
