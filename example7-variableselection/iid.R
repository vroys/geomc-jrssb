## Example 7 (Bayesian variable selection): Table 4 and Tables S9-S10.
## iid.R, compsymm.R, ar.R, factor.R and extreme.R correspond to the five simulation designs.
## The different tables correspond to different values of R^2; they are obtained by setting the
## value of Rsquared in iid.R, ar.R, factor.R, compsymm.R and extreme.R
## (Rsquared <- 0.9 for Table 4, 0.75 for Table S9 and 0.6 for Table S10).
## The summary numbers in the tables are obtained as shown at the bottom of iid.R (save res.store
## for the other designs in the same way and apply the same summary code).
## For testing, the values of n.iter1, n.iter2 and N.rep below (and ncovar) can be decreased, as the
## original settings (100 replications, p = 10,000, 50,000 RW iterations) take a long time to run.
## n.chains is the number of samplers compared (2 geometric and 2 RW chains) and should be kept at 4.
## Run this script with the working directory set to this folder
## (example7-variableselection/), e.g. setwd("path/to/geomc-jrssb/example7-variableselection").

library(Matrix)
library(compiler)
library(geommc)
source('rwvs.R')
source("gen_xmat.R")
source("gen_y.R")

ncovar = 10000
nonzero = 5#iid, cs, factor, extreme
trueidx <- 1:5  #iid, cs, factor, extreme
nonzero.value <- c(0.50, 0.75, 1.00, 1.25, 1.50) #iid


TrueBeta = numeric(ncovar)
TrueBeta[trueidx] <- nonzero.value
Rsquared <- 0.9

n.train = 400; n.test = 400


n.iter1=100;n.iter2=50000
N.rep=100
n.chains=4
res.store=array(0,c(N.rep,12,n.chains))
time.store=matrix(0,N.rep,n.chains)
max.log.post.store=matrix(0,N.rep,n.chains)
iter.mode=matrix(0,N.rep,n.chains)
truemode=matrix(0,N.rep,1)

for(i in seq(1,N.rep,1)){
  set.seed(i)
  xmat.train <- matrix(rnorm(n.train*ncovar), n.train, ncovar) #iid
  xmat.test <- matrix(rnorm(n.test*ncovar), n.test, ncovar) #iid
   sigma <- calsigma(Rsquared, trueidx, TrueBeta, type = "iid")
  y.train <- gen_y(xmat.train, sigma, TrueBeta)
  y.test <- gen_y(xmat.test, sigma, TrueBeta)


 ptm=proc.time()
  res1<-geomc.vs(X=xmat.train,y=y.train,n.iter=n.iter1,initial=NULL, model.summary = TRUE)
    time.taken<-proc.time() -ptm
  time.store[i,1]=time.taken[3]
   ptm=proc.time()
  res2<-geomc.vs(X=xmat.train,y=y.train,n.iter=n.iter1,initial=NULL,symm=FALSE,model.summary = TRUE)
   time.taken<-proc.time() -ptm
  time.store[i,2]=time.taken[3]
   ptm=proc.time()
  res3<-rw.vs(X=xmat.train,y=y.train,n.iter=n.iter2,initial=NULL)
  time.taken<-proc.time() -ptm
  time.store[i,3]=time.taken[3]
   ptm=proc.time()
  res4<-rw.vs(X=xmat.train,y=y.train,n.iter=n.iter2,initial=NULL,symm=FALSE)
  time.taken<-proc.time() -ptm
  time.store[i,4]=time.taken[3]

  mc.store=list(res1,res2,res3,res4)

  log.post1<-res1$log.p
  log.post2<-res2$log.p
  log.post3<-res3$log.p
   log.post4<-res4$log.p

  max.log.post.store[i,1]<-max(log.post1)
  max.log.post.store[i,2]<-max(log.post2)
  max.log.post.store[i,3]<-max(log.post3)
   max.log.post.store[i,4]<-max(log.post4)

 max.log.post<- max(max.log.post.store[i,])
 true.log.post<-logp.u(trueidx,xmat.train,y.train, lam = nrow(xmat.train)/ncol(xmat.train)^2,w = sqrt(nrow(xmat.train))/ncol(xmat.train))
  truemode[i,1]<-ifelse(abs(max.log.post-true.log.post) < 1e-10, 1,0)

  idx<-which(log.post1-max.log.post>=-1e-10)
  iter.mode[i,1]<- ifelse(length(idx)==0, NA, min(idx))

    idx<-which(log.post2-max.log.post>=-1e-10)
  iter.mode[i,2]<- ifelse(length(idx)==0, NA, min(idx))

    idx<-which(log.post3-max.log.post>=-1e-10)
  iter.mode[i,3]<- ifelse(length(idx)==0, NA, min(idx))

    idx<-which(log.post4-max.log.post>=-1e-10)
  iter.mode[i,4]<- ifelse(length(idx)==0, NA, min(idx))


  for(j in 1:4){
    model.med <- mc.store[[j]]$median.model
    beta <- beta_med(xmat.train, y.train, model.med)
  y.pred <- beta[1] + xmat.test %*% beta[-1]
  mspe <- sum((y.test-y.pred)^2)/n.test
  sse.beta <- sum((TrueBeta-beta[-1])^2)
  includemed <- ifelse (all(trueidx %in% model.med), 1, 0)
  if (length(model.med) != 0){
     fdrmed <- sum(!(model.med %in% trueidx), na.rm = T)/length(model.med)
  } else {
    fdrmed <- 0
  }
  fnrmed <- (length(trueidx) - length(intersect(model.med, trueidx)))/(length(trueidx))
  jaccardmed <- length(intersect(model.med, trueidx)) / length(union(model.med, trueidx))
  nvarsmed <- length(model.med)
  ar<-mc.store[[j]]$acceptance.rate
res.store[i,,j]<-c(time.store[i,j],max.log.post.store[i,j],iter.mode[i,j],truemode[i,1],ar,mspe,sse.beta,nvarsmed,includemed,fdrmed,fnrmed,jaccardmed)
  }
}

## Note: the file name is not changed automatically with Rsquared; rename it for each R^2 value.
save(res.store,file = "Rsqpt6IIDGeo100RW50k.RData")


rm(list=ls())
load("Rsqpt6IIDGeo100RW50k.RData")

## Summary of the four chains (rows: RW1, GMC1, RW2, GMC2; columns: Success, N_success, Time, MSPE,
## MSE_beta, model size, coverage, FDR, FNR, Jaccard index). Use the same n.iter1 and n.iter2 as above.
n.iter1=100
n.iter2=50000
n.chains=4


summa.mat<-matrix(0,n.chains,16)
iter.vec=c(n.iter1,n.iter1,n.iter2,n.iter2)
for(j in 1:4){
  summa.mat[j,1:12]<-colMeans(res.store[,,j])
  summa.mat[j,13]<-sum(!is.na(res.store[,3,j]))
  summa.mat[j,14]<-median(res.store[,3,j],na.rm=T)
  summa.mat[j,15]<-median(res.store[,1,j])
  summa.mat[j,16]<- summa.mat[j,14]*summa.mat[j,15]/iter.vec[j]
}
aa1=cbind(summa.mat[,13:14],summa.mat[,16],summa.mat[,6:12])
round(rbind(aa1[3,],aa1[1,],aa1[4,],aa1[2,]),digits=3)
