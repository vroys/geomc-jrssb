## Example 4 (six-mode target): Figure 5, Figure S8 and Table S4
## Run this script with the working directory set to this folder
## (example4-sixmode/), e.g. setwd("path/to/geomc-jrssb/example4-sixmode").

library(pracma)
library(geommc)
library(ggplot2)
library(grid)
library(gridExtra)
library(ggeasy)
library(mcmcse)
library(cubature)
#log joint density
log.target <- function(x){
  if(abs(x[1]) >10 || abs(x[2]) >10) return(-Inf)
  d <- -x[1]^2+x[1]*csc(x[2])^5-0.5*csc(x[2])^10
  return(d)
}
#joint Dist
den <- function(x, y){
  d <- exp((-1/2)*(x^2))*exp((-1/2)*((csc(y)^5 - x)^2)) ##it is not csc(y^5)
  return(d)
}

#Full Cond of X
x_den <- function(x, y){
  z <- ifelse((x<=10 & x>=-10), 1,0)
  return(exp(-0.5*(2*x^2 - 2*x*csc(y)^5))*z)
}

#Full Cond of Y
y_den <- function(x, y){
  z <- ifelse((y<=10 & y>=-10), 1,0)
  return(exp(-0.5*((csc(y)^10 - 2*x*csc(y)^5)))*z)
}
#RW within Gibbs
metro_sw <- function(x_s, y_s, td)
{
  x <- rep(NA, td)
  y <- rep(NA, td)

  x[1] <- x_s
  y[1] <- y_s
  ctr.x<-0
  ctr.y<-0

  for(i in 2:td)
  {
    x_p <- rnorm(1, x[i-1], 0.1)
    ap_x <- min((log(x_den(x_p, y[i-1])) - log(x_den(x[i-1], y[i-1]))), 0)
    v <- runif(1,0,1)
    if(log(v) <= ap_x){
      x[i] <- x_p
      ctr.x<-ctr.x+1
    }
    else {
      x[i] <- x[i-1]
    }

    y_p <- rnorm(1, y[i-1], 0.1)
    ap_y <- min((log(y_den(x[i], y_p)) - log(y_den(x[i], y[i-1]))), 0)
    u <- runif(1,0,1)
    if(log(u) <= ap_y){
      y[i] <- y_p
      ctr.y<-ctr.y+1
    }
    else {
      y[i] <- y[i-1]
    }
  }
  samp <- rbind(x, y)
  return(list(samples = samp, acceptance.rate.x = ctr.x/td, acceptance.rate.y = ctr.y/td))
}
ptm=proc.time()
set.seed(3)
res <- metro_sw(.05,1.5, 100000)
proc.time() -ptm

x <- seq(-4, 4, 0.1)
y <- seq(-10, 10, 0.1)

norm.const<-divonne(function(x) den(x[1],x[2]), lowerLimit=c(-10,-10), upperLimit =c(10,10),absTol = 1e-2)$integral

x <- seq(-4, 4, 0.05)
y <- seq(-10, 10, 0.1)
x.den=numeric(length(x))
for(i in 1:length(x)){
  dens1=function(z) den(x[i],z)
  x.den[i]=integrate(function(z) dens1(z), lower=-10, upper =10,abs.tol = 1e-2)$value
  }
x.den=x.den/norm.const

y.den=numeric(length(y))
for(i in 1:length(y)){
  dens1=function(z) den(z,y[i])
  y.den[i]=integrate(function(z) dens1(z), lower=-10, upper =10,abs.tol = 1e-2)$value
  }
y.den=y.den/norm.const

plot.dens.x=data.frame(x=seq(-4, 4, 0.05), x.den=x.den)
plot.dens.y=data.frame(y <- seq(-10, 10, 0.1), y.den=y.den)

#log of full Cond of w (x) given z
log.w_den <- function(x,z){
   if(abs(x)>10){
    return(-Inf)
  }else{
  return(-x^2 +x*csc(z)^5)
  }
}

#log of full Cond of z (x) given w
log.z_den <- function(x,w){
  if(abs(x)>10){
    return(-Inf)
  }else{
    return(-0.5*csc(x)^10 +w*csc(x)^5)
  }
}

mean.base = function(x) x
var.base = function(x) 0.01
dens.base=function(y,x) dnorm(y, mean=x,sd=0.1)
samp.base=function(x) x+0.1*rnorm(1)

mean.ap.tar=function(x) 0
var.ap.tar=function(x) 30^2
sq.x=30
dens.ap.tar=function(y,x) dnorm(y,sd=sq.x)
samp.ap.tar=function(x,kk=1) sq.x*rnorm(1)

#---------------------------------------
  geomc.y.gibbs<-function(initial,n.iter){
  samp=matrix(0,nr=2,nc=n.iter)
  ctr.x<-0
  ctr.y<-0
 samp[,1]=initial
  curr=samp[1,1]
  log.x.den.curr=log(x_den(curr, samp[2,1]))
  for(i in 2:n.iter){
    x_p <- rnorm(1, curr, 0.1)
    log.x.den.prop=log(x_den(x_p, samp[2,(i-1)]))
    ap_x <-  log.x.den.prop - log.x.den.curr
    if(ap_x >=0 || log(runif(1)) <= ap_x){
      curr <- x_p
      log.x.den.curr=log.x.den.prop
      ctr.x<-ctr.x+1
    }
      samp[1,i] <- curr
    log.target2=function(x) log.z_den(x,samp[1,i])
    res=geomc(logp=list(log.target=log.target2,mean.base = mean.base,var.base= var.base,dens.base=dens.base,samp.base=samp.base,mean.ap.tar=mean.ap.tar,var.ap.tar=var.ap.tar,dens.ap.tar=dens.ap.tar,samp.ap.tar=samp.ap.tar), initial=samp[2,(i-1)],n.iter=1,show.progress=FALSE)
      samp[2,i] =as.numeric(res$samples)
    ctr.y<-ctr.y+res$acceptance.rate
  }
          return(list(samples = samp, acceptance.rate.x = ctr.x/n.iter, acceptance.rate.y = ctr.y/n.iter))
  }

ptm=proc.time()
set.seed(3)
res=geomc.y.gibbs(initial=c(.05,1.5),n.iter=100000) #works
proc.time() -ptm

#--------------------------------
  #GMC for both x and y
geomc.gibbs<-function(initial,n.iter){
  samp=matrix(0,nr=2,nc=n.iter)
  ctr.x<-0
  ctr.y<-0
  samp[,1]=initial
  for(i in 2:n.iter){
    log.target1=function(x) log.w_den(x,samp[2,(i-1)])
    res=geomc(logp=list(log.target=log.target1, mean.base = mean.base,var.base= var.base,dens.base=dens.base,samp.base=samp.base,mean.ap.tar=mean.ap.tar,var.ap.tar=var.ap.tar,dens.ap.tar=dens.ap.tar,samp.ap.tar=samp.ap.tar), initial=samp[1,(i-1)],n.iter=1)
    samp[1,i] =as.numeric(res$samples)
    ctr.x<-ctr.x+res$acceptance.rate
    log.target2=function(x) log.z_den(x,samp[1,i])
    res=geomc(logp=list(log.target=log.target2, mean.base = mean.base,var.base= var.base,dens.base=dens.base,samp.base=samp.base,mean.ap.tar=mean.ap.tar,var.ap.tar=var.ap.tar,dens.ap.tar=dens.ap.tar,samp.ap.tar=samp.ap.tar), initial=samp[2,(i-1)],n.iter=1)
      samp[2,i] =as.numeric(res$samples)
    ctr.y<-ctr.y+res$acceptance.rate
  }
          return(list(samples = samp, acceptance.rate.x = ctr.x/n.iter, acceptance.rate.y = ctr.y/n.iter))
    }
ptm=proc.time()
set.seed(3)
res=geomc.gibbs(initial=c(.05,1.5),n.iter=100000) #works
proc.time() -ptm




saveRDS(res, file = "geomrwingibbs.rds")

## Figure 5 and Figure S8 are produced by this same plotting command applied to two different
## outputs `res`:
##   * Figure 5, left panel  (six.marg.rwingibbs.pdf):      res <- metro_sw(.05, 1.5, 100000)      (RW-w-Gibbs)
##   * Figure 5, right panel (six.marg.geomrwingibbs.pdf):  res <- geomc.gibbs(c(.05, 1.5), 100000) (GMC(RW)-w-Gibbs)
##   * Figure S8 (six.marg.geom.y.rwingibbs.pdf):           res <- geomc.y.gibbs(c(.05, 1.5), 100000) (GMC(X_2)-w-Gibbs)
## Run the corresponding sampler above (each with set.seed(3)), then run the command below with
## the matching file name. All three outputs store the samples as a 2 x n.iter matrix.
pdf("six.marg.geomrwingibbs.pdf",onefile=FALSE,
    width=8, height=3, pointsize=10)
grid.arrange(
  ggplot() +
    geom_line(data = plot.dens.x, aes(x = x, y = x.den),
              color = "blue", size = 1) +
    geom_histogram(aes(x = res$samples[1,], y = ..density..),
                   binwidth = .3, fill = "red", alpha = 0.4, color = "black")+labs(x = "x", y = "")+scale_x_continuous(breaks=c(-4,0,4))+scale_y_continuous(breaks=c(0.0,0.3))+theme(axis.text=element_text(size=24),axis.title=element_text(size=24)),
  ggplot() +
    geom_line(data = plot.dens.y, aes(x = y, y = y.den),
              color = "blue", size = 1) +
    geom_histogram(aes(x = res$samples[2,], y = ..density..),
                   binwidth = .5, fill = "red", alpha = 0.4, color = "black") +
    labs(x = "y", y = "")+scale_x_continuous(breaks=c(-10,-5,0,5,10))+scale_y_continuous(breaks=c(0.0,0.15))+theme(axis.text=element_text(size=24),axis.title=element_text(size=24)), nrow=1, ncol=2)
dev.off()

