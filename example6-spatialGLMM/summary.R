## Example 6 (Bayesian spatial GLMM, Rongelap data): Table 3 and Table S8.
## Each of rw.R, mala.R, mmala.R, gmcrw.R, gmcmala.R and gmcmmala.R runs one Markov chain and saves its
## output in poissonlog_<sampler>.Rdata; summary.R computes the numbers reported in the tables
## (change the file name in load() to the sampler of interest).
## Run this script with the working directory set to this folder
## (example6-spatialGLMM/), e.g. setwd("path/to/geomc-jrssb/example6-spatialGLMM").

library(mcmcse)
library(geommc)
load('poissonlog_mala.Rdata')
res$time.taken
res$ar_S
res$ar_theta_2
 res$ar_theta_3
rowMeans(res$S_list)
mean(res$beta_list)
rowMeans(res$theta_list)
multiESS(t(res$S_list))
ess(t(res$beta_list))
ess(res$theta_list[1,])
 ess(res$theta_list[2,])
ess(res$theta_list[3,])
N=157
ess_indmh<-rep(0,N)
for (j in 1:N){
  ess_indmh[j]<-ess(res$S_list[j,])
}
ess.quant<-round(quantile(ess_indmh, c(0,.5,1)))
ess.quant
multiESS(t(res$S_list))/res$time.taken[3]
round(ess.quant/res$time.taken[3],3)
round(geommc:::msejd(res$S_list),3)
round(geommc:::msejd(res$beta_list),3)
round(geommc:::msejd(res$theta_list[1,]),3)
round(geommc:::msejd(res$theta_list[2,]),3)
round(geommc:::msejd(res$theta_list[3,]),3)
ssq=colSums(res$S_list^2)
round(acf(ssq,plot=F,lag.max=10)$acf[-1],3)
round(acf(t(res$beta_list),plot=F,lag.max=10)$acf[-1],3)
round(acf(res$theta_list[1,],plot=F,lag.max=10)$acf[-1],3)
round(acf(res$theta_list[2,],plot=F,lag.max=10)$acf[-1],3)
round(acf(res$theta_list[3,],plot=F,lag.max=10)$acf[-1],3)

