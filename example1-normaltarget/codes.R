## Example 1 (normal target): Figure S2 (trace plots) and Figure S3 (proposal densities)
## Run this script with the working directory set to this folder
## (example1-normaltarget/), e.g. setwd("path/to/geomc-jrssb/example1-normaltarget").

library(geommc)
source('../common/rw.R')
source('../common/indmh.R')

###############Example 1
##Normal(0, 1) target

log.target = function(y) dnorm(y,log=TRUE)
######################################################
## MH independence sampler for normal
######################################################
n.iter= 1000
set.seed(3)
samps=ind_mc(n.iter,initial=-5,prop_mean=1,prop_sig=1)

 pdf("normindstneg5new.pdf",onefile=FALSE,
 width=2, height=2.5, pointsize=10)
plot(c(0,1000),c(-5.1,3),type="n",xlab="(a)",ylab="",main="", xaxt = "n", yaxt = "n")
axis(1, at = c(200, 800),
     labels = c("200", "800"))
axis(2, at = c(-4, 0),
     labels = c("-4", "-0"))
lines(1:n.iter,samps$samples,lty=1,col="blue")
dev.off()

set.seed(3)
samps=ind_mc(n.iter,initial=-10,prop_mean=1,prop_sig=1)

 pdf("normindstneg10new.pdf",onefile=FALSE,
 width=2, height=2.5, pointsize=10)
#par(mfrow=c(2,2))
plot(c(0,1000),c(-12,-8),type="n",xlab="(b)",ylab="",main="", xaxt = "n", yaxt = "n")
axis(1, at = c(200, 800),
     labels = c("200", "800"))
axis(2, at = c(-11, -9),
     labels = c("-11", "-9"))
lines(1:n.iter,samps$samples,lty=1,col="blue")
dev.off()

######################################################
## geometric MH sampler for normal
###f=N(1,1); k=1; g=N(0,1)=pi
######################################################
mean.base=function(x) 1
var.base=function(x) 1
dens.base=function(y,x) dnorm(y, mean=1,sd=1)
samp.base=function(x) 1+rnorm(1)
dens.ap.tar=function(y,x) dnorm(y)
samp.ap.tar=function(x,kk=1) rnorm(1)
mean.ap.tar=function(x) 0
var.ap.tar=function(x) 1

set.seed(3)
samps = geomc(logp=list(log.target=log.target,mean.base=mean.base,var.base=var.base,dens.base=dens.base,samp.base=samp.base,mean.ap.tar=mean.ap.tar,var.ap.tar=var.ap.tar,dens.ap.tar=dens.ap.tar,samp.ap.tar=samp.ap.tar),initial=-10,n.iter=n.iter,eps=0.5,ind=TRUE,gaus=TRUE)

 pdf("normmmhneg10new.pdf",onefile=FALSE,
 width=2, height=2.5, pointsize=10)
#par(mfrow=c(2,2))
plot(c(0,1000),c(-10,3),type="n",xlab="(c)",ylab="",main="", xaxt = "n", yaxt = "n")
axis(1, at = c(200, 800),
     labels = c("200", "800"))
axis(2, at = c(-8, 0),
     labels = c("-8", "0"))
lines(1:n.iter,samps$samples,lty=1,col="blue")
dev.off()

set.seed(3)
samps = geomc(logp=list(log.target=log.target,mean.base=mean.base,var.base=var.base,dens.base=dens.base,samp.base=samp.base,mean.ap.tar=mean.ap.tar,var.ap.tar=var.ap.tar,dens.ap.tar=dens.ap.tar,samp.ap.tar=samp.ap.tar),initial=-30,n.iter=n.iter,eps=0.5,ind=TRUE,gaus=TRUE)

 pdf("normmmhneg30new.pdf",onefile=FALSE,
 width=2, height=2.5, pointsize=10)
#par(mfrow=c(2,2))
plot(c(0,1000),c(-30,4),type="n",xlab="(c)",ylab="",main="", xaxt = "n", yaxt = "n")
axis(1, at = c(200, 800),
     labels = c("200", "800"))
axis(2, at = c(-20, 0),
     labels = c("-20", "0"))
lines(1:n.iter,c(-30,samps$samples[-n.iter]),lty=1,col="blue")
dev.off()
######################################################
## geometric MH sampler for normal
###f=N(1,1); k=1; g=N(0,900)
######################################################

mean.base=function(x) 1
var.base=function(x) 1
dens.base=function(y,x) dnorm(y, mean=1,sd=1)
samp.base=function(x) 1+rnorm(1)
dens.ap.tar=function(y,x) dnorm(y,sd=30)
samp.ap.tar=function(x,kk=1) 30*rnorm(1)
mean.ap.tar=function(x) 0
var.ap.tar=function(x) 900

set.seed(3)
samps = geomc(logp=list(log.target=log.target,mean.base=mean.base,var.base=var.base,dens.base=dens.base,samp.base=samp.base,mean.ap.tar=mean.ap.tar,var.ap.tar=var.ap.tar,dens.ap.tar=dens.ap.tar,samp.ap.tar=samp.ap.tar),initial=-50,n.iter=n.iter,eps=0.5,ind=TRUE,gaus=TRUE)

 pdf("normmmhneg50new.pdf",onefile=FALSE,
 width=2, height=2.5, pointsize=10)
plot(c(0,1000),c(-50,4),type="n",xlab="(d)",ylab="",main="", xaxt = "n", yaxt = "n")
axis(1, at = c(200, 800),
     labels = c("200", "800"))
axis(2, at = c(-40, 0),
     labels = c("-40", "0"))
lines(1:n.iter,c(-50,samps$samples[-n.iter]),lty=1,col="blue")
dev.off()

####proposal plot for varying epsilon
# Define Gaussian density
gaussian_pdf <- function(x, mu, sigma) {
  (1 / (sqrt(2 * pi) * sigma)) * exp(-0.5 * ((x - mu) / sigma)^2)
}


#eta
eta <-function(f, g,theta) {
  #  theta<-geommc:::bc(mu1,mu2,sigma1,sigma2,TargetOnly = F)[,2]
  (sqrt(g) - cos(theta)*sqrt(f)) /sin(theta)
  
}

proposal <- function(f, g, eps,mu1,mu2,sigma1,sigma2) {
  theta<-geommc:::bc(mu1,mu2,sigma1,sigma2,diag_var = T)[,2]
  cos(eps* theta)^2 * f + sin(eps * theta)^2*eta(f,g,theta)^2
}

x <- seq(-4, 5, length.out = 2000)


# Define two Gaussians

mu1 <- 1; sigma1 <- 1
mu2 <- 0;  sigma2 <-1


f <- gaussian_pdf(x, mu1, sigma1)
g <- gaussian_pdf(x, mu2, sigma2)

#eps_values <- c(0.01, 0.2, 0.5, 0.8, 0.99)
eps_values <- c(0.01, 0.5, 0.99)
#proposal_colors <- c("darkgreen", "purple", "orange", "brown", "cyan")  # distinct from f and g
proposal_colors <- c("darkgreen", "purple", "orange")  # distinct from f and g
#proposal_lty <- c(3, 4, 5, 6, 7)  # different from f (2) and g (1)
proposal_lty <- c(3, 4, 5)  # different from f (2) and g (1)

# Compute all proposal curves
proposal_list <- lapply(eps_values, function(eps) proposal(f, g, eps, mu1, mu2, sigma1, sigma2))

pdf("examp1propwitheps.pdf", width = 5.6, height = 3.4)
plot(NA, NA, type = "n", xlim = c(-4, 5), ylim = c(0, max(c(f, g, unlist(proposal_list)))),
     ylab = "", xlab = "x", main = "")

# Plot f and g
lines(x, g, col = "red", lty = 1, lwd = 2)    # g solid red
lines(x, f, col = "blue", lty = 2, lwd = 2)   # f dashed blue

# Add proposal curves for each eps
for (i in seq_along(eps_values)) {
  lines(x, proposal_list[[i]], col = proposal_colors[i], lty = proposal_lty[i], lwd = 1.5)
}

# Legend
legend("topright",
       legend = c(expression(g),  # or replace it with expression(psi)
                  expression(f),    # f remains as is
                  lapply(eps_values, function(eps) bquote(phi[.(eps)]))), # phi_eps
       col = c("red", "blue", proposal_colors),
       lty = c(1, 2, proposal_lty),
       lwd = c(2, 2, rep(1.5, length(eps_values))),
       bty = "n")

dev.off()
