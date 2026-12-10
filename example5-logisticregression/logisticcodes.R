## Example 5 (Bayesian logistic regression): Pima Indian data, Table 2 and Table S5
##
## NOTE on the format of the Markov chain output. The samplers do not all store the draws in
## the same orientation:
##   * rows are the iterations (n.iter x p matrix): rw_mc, ind_mc, mixture_mh (../common/) and
##     geomc() of the geommc package;
##   * columns are the iterations (p x n.iter matrix): geom_mc (geommc.R), ggeom_mc (gengeommc.R),
##     mala_mc (mala.R), mmala_mc (mmala.R), run_hmc (hmc.R) and the GMC(MMALA) code (geommala.R).
## The summary code at the end of this file (mESS, ESS, MSJD and autocorrelations) must be
## applied accordingly, i.e., with samps (or t(samps)) having the iterations in the rows for
## multiESS(), ess() of each column and geommc:::msejd().
## The custom samplers used for the paper are given below; several alternative ways of running the
## geometric chains with the package function geomc() are also included.
## Run this script with the working directory set to this folder
## (example5-logisticregression/), e.g. setwd("path/to/geomc-jrssb/example5-logisticregression").

library(geommc)
library(mvtnorm)
library(mlbench)
library(cubature)
library(mcmcse)
library(broom)
pima=data(PimaIndiansDiabetes2)

pima=PimaIndiansDiabetes2
 pima=subset(pima,select=-insulin)
 pima=pima[!is.na(pima$triceps) & !is.na(pima$pressure) & !is.na(pima$mass) & !is.na(pima$glucose),]
 length(pima$triceps)
y.obs=pima$diabetes=="pos"
y.obs=as.numeric(y.obs)
 X=unname(pima[,1:7])
 X=as.matrix(X)
X=cbind(1,scale(X))

fit.glm=glm(y.obs~X[,-1],,family=binomial(link="logit"))
bethat=broom::tidy(fit.glm)$estimate
pp <- fitted(fit.glm)
W <- diag(pp*(1-pp))

log.target =function(beta){
  xbet=X%*%beta
  logp=ifelse(xbet<0,xbet-log1p(exp(xbet)),-log1p(exp(-xbet)))
  logq=ifelse(xbet<0,-log1p(exp(xbet)),-xbet-log1p(exp(-xbet)))
  return(sum(logp[y.obs==1])+sum(logq[y.obs==0]) -
    0.5 * sum(backsolve(chol.Q0,beta-mu0,transpose=T)^2))
}

############################
p=dim(X)[2]
mu0=rep(0,p)##prior mean
Q0=10^3*diag(p) ##prior covariance matrix
chol.Q0=chol(Q0)
Q0inv=chol2inv(chol.Q0)
sig.mat <- chol2inv(chol(t(X)%*%W%*%X +Q0inv))
d=length(bethat)
sig_f=0.3*sig.mat
sig_g=sig.mat
chol.sigf=chol(sig_f)
chol.sigg=chol(sig_g)

#############################################
##Random walk Metropolis

source('../common/rw.R')
ptm=proc.time()
set.seed(3)
result=rw_mc(100000,mu0,sig_f)
tm=proc.time() -ptm

##started at rep(-2,8), some results remain similar
ptm=proc.time()
set.seed(3)
result=rw_mc(100000,rep(-2,8),sig_f)
tm=proc.time() -ptm


######################################################
## MH independence samper
######################################################

source('../common/indmh.R')

ptm=proc.time()
set.seed(3)
result=ind_mc(100000,mu0,bethat,sig_g)
tm=proc.time() -ptm

##started at rep(-2,8) results in acceptance rate=0
ptm=proc.time()
set.seed(3)
result=ind_mc(100000,rep(-2,8),bethat,sig_g)
tm=proc.time() -ptm


##Ind(f_1)
ptm=proc.time()
set.seed(3)
result=ind_mc(100000,mu0,mu0,10^{-6}*diag(8))
tm=proc.time() -ptm
################################################
## Mixture MH samper
######################################################

source('../common/mixturemh.R')
#p_ind= 0.5 (MMH1),  = 0.1 (MMH2) = 0.9 (MMH3).

set.seed(3)
result=mixture_mh(100000,initial =mu0,prop_mean =bethat,prop_sig = sig_g, rw_sig =sig_f, p_ind = 0.9)


## ######################################################
##geometric MCMC

####################################################
dens_g=function(y,x) exp(ldens_mvnorm(y, bethat, sig_g)) #dmvnorm(y, bethat, sig_g)
#this is g(y|x); note that it's written as a function of x although it's not
samp_g<-function(x,kk=1){
  return(bethat+crossprod(chol.sigg,rnorm(d)))
}
##RW sampler
dens_f=function(y,x) exp(ldens_mvnorm(y, x,sig_f))##dmvnorm(y, x,sig_f)#this is f(y|curr=x) #for rw
samp_f=function(x) x+crossprod(chol.sigf,rnorm(d)) #for rw

##Indep sampler
dens_f=function(y,x) exp(ldens_mvnorm(y, mu0,sig_f)) #for indep
samp_f=function(x) mu0+crossprod(chol.sigf,rnorm(length(mu0))) #for ind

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

invnegd2log_psi=function(beta){
  xbet=as.numeric(X%*%beta)
  xi=exp(ifelse(xbet<0,xbet-log1p(exp(xbet)),-log1p(exp(-xbet))))
  sq.lam=sqrt(xi*(1-xi))
  return(chol2inv(chol(crossprod(matrix(sq.lam*c(X),nc=p))+Q0inv)))
}

negd3log_psi=function(beta,j){
  xbet=as.numeric(X%*%beta)
  xi=exp(ifelse(xbet<0,xbet-log1p(exp(xbet)),-log1p(exp(-xbet))))
  lam=xi*(1-xi)*(1-2*xi)*X[,j]
  return(t(X)%*%matrix(lam*c(X),nc=p))
}

###GMC(RW)

source('geommc.R')

ptm=proc.time()
set.seed(3)
result=geom_mc(1,100000,mu0,eps=.5,ind=FALSE,gaus=TRUE,imp=c(FALSE,n.samp=1000,samp.base=FALSE),a=.5,mu_f=mu0,sig_f=sig_f,mu_g=bethat,sig_g=sig_g)
tm=proc.time() -ptm

####can also run
ptm=proc.time()
set.seed(3)
result=geomc(logp=list(log.target = log.target,mean.base = function(x) x, var.base = function(x) sig_f,
                       dens.base=function(y,x) exp(geommc:::ldens_mvnorm(y, x,sig_f)),
                       samp.base=function(x) x+crossprod(chol.sigf,rnorm(p)),
                       mean.ap.tar = function(x) bethat, var.ap.tar = function(x) sig_g,dens.ap.tar=function(y,x) exp(geommc:::ldens_mvnorm(y, bethat, sig_g)),
                       samp.ap.tar =function(x,kk=1){
                         return(bethat+crossprod(chol.sigg,rnorm(p)))
                       }),initial=mu0,n.iter=100000)
tm=proc.time() -ptm

###or
ptm=proc.time()
set.seed(3)
result=geomc(logp=list(log.target = log.target, mean.base = function(x) x, var.base = function(x) sig_f,
                       mean.ap.tar = function(x) bethat, var.ap.tar = function(x) sig_g),initial=mu0,n.iter=100000)
tm=proc.time() -ptm
###or
ptm=proc.time()
set.seed(3)
geomc(logp=list(log.target = log.target, mean.base = function(x) x, var.base = function(x) sig_f,
                mean.ap.tar = list(bethat), var.ap.tar = list(sig_g)),initial=mu0,n.iter=10)
tm=proc.time() -ptm
#with initial rep(-2, 8)

ptm=proc.time()
set.seed(3)
result=geomc(logp=list(log.target = log.target,mean.base = function(x) x, var.base = function(x) sig_f,
                       mean.ap.tar = function(x) bethat, var.ap.tar = function(x) sig_g),initial=rep(-2,8),n.iter=100000)
tm=proc.time() -ptm

###GMC(rw) with non informative g=f_1

ptm=proc.time()
set.seed(3)
result=geom_mc(1,100000,mu0,eps=.5,ind=,gaus=TRUE,imp=c(FALSE,n.samp=1000,samp.base=FALSE),a=.5,mu_f=mu0,sig_f=sig_f,mu_g=mu0,sig_g=10^{-6}*diag(8))
tm=proc.time() -ptm

###GMC(ind)
ptm=proc.time()
set.seed(3)
result=geomc(logp=list(log.target = log.target,mean.base = function(x) mu0, var.base = function(x) sig_f,
                       mean.ap.tar = function(x) bethat, var.ap.tar = function(x) sig_g),initial=mu0,n.iter=100000,ind=TRUE)
tm=proc.time() -ptm

###GMC(ind) with wrong f

dens_f=function(y,x) exp(ldens_mvnorm(y, mu0,10^{-6}*diag(8))) #for indep
samp_f=function(x) mu0+crossprod(10^{-3}*diag(8),rnorm(length(mu0))) #for ind

ptm=proc.time()
set.seed(3)
result=geom_mc(1,100000,mu0,eps=.5,ind=TRUE,gaus=TRUE,imp=c(FALSE,n.samp=1000,samp.base=FALSE),a=.5,mu_f=mu0,sig_f=10^{-6}*diag(8),mu_g=bethat,sig_g=sig.mat)
tm=proc.time() -ptm

######################################################
## MALA
######################################################
source('mala.R')

ptm=proc.time()
set.seed(3)
result=mala_mc(100000,mu0,0.01)
tm=proc.time() -ptm


######################################################
## MMALA
######################################################

source('mmala.R')

ptm=proc.time()
set.seed(3)
result=mmala_mc(100000,mu0,2)
tm=proc.time() -ptm

##########################################################
##geometric MALA and geometric MMALA
source('gengeommc.R')

##GMC(MALA) sampler

h=0.01;sq.h=sqrt(h)
mean_base=function(x) x+h*dlog_psi(x)/2
var_base=function(x)  h*diag(d)
dens_base=function(y,x) exp(ldens_mvnorm(y, x+h*dlog_psi(x)/2, h*diag(d)))
samp_base=function(x) x+h*dlog_psi(x)/2+sq.h*rnorm(d)

sig.mat <- chol2inv(chol(t(X)%*%W%*%X +Q0inv))
d=length(bethat)

chol.sigg=chol(sig.mat)
mean_ap.tar=function(x) bethat
var_ap.tar=function(x) sig.mat

dens_ap.tar=function(y,x) exp(ldens_mvnorm(y, bethat, sig.mat))
#this is g(y|x), the approximate target density; note that it's written as a function of x although it's not
samp_ap.tar<-function(x,kk=1){
  return(bethat+crossprod(chol.sigg,rnorm(d)))
}

ptm=proc.time()
set.seed(3)
result=ggeom_mc(1,100000,mu0,eps=.5,ind=FALSE,gaus=TRUE,imp=c(FALSE,n.samp=1000,samp.base=FALSE),a=.5,log_psi=log.target,dens_f=dens_base,samp_f=samp_base,dens_g=dens_ap.tar,samp_g=samp_ap.tar,mu_f=mean_base,sig_f=var_base,mu_g=mean_ap.tar,sig_g=var_ap.tar)
tm=proc.time() -ptm

##GMC(MMALA) sampler

source('geommala.R')
#samps is the 8 by 100000 matrix with MCMC samples

###HMC
source('hmc.R')
set.seed(3)
result=run_hmc(100000, eps = 0.13, L = 10, beta_init = mu0)


#samps=result$samps
#result$accep.rate
samps=result$samples
result$acceptance.rate
#rowMeans(samps)
colMeans(samps)
#multiESS(t(samps))
multiESS(samps)
geommc:::msejd(samps)
ess_indmh<-rep(0,d)

# for (j in 1:d){
#   ess_indmh[j]<-ess(samps[j,])
# }
# 
# acf_indmh<-matrix(0,nrow=10,ncol=d)
# for (i in 1:d){
#   acf_indmh[,i]<-acf(samps[i,],plot=F,lag.max=10)$acf[-1]
# }
# acf(apply(result$samps,2,function(beta) crossprod(X%*%beta)),plot=F,lag.max=10)$acf[-1]

for (j in 1:d){
  ess_indmh[j]<-ess(samps[,j])
}

acf_indmh<-matrix(0,nrow=10,ncol=d)
for (i in 1:d){
  acf_indmh[,i]<-acf(samps[,i],plot=F,lag.max=10)$acf[-1]
}
acf(apply(samps,1,function(beta) crossprod(X%*%beta)),plot=F,lag.max=10)$acf[-1]

