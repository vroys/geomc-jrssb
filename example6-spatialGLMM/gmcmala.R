## Example 6 (Bayesian spatial GLMM, Rongelap data): Table 3 and Table S8.
## Each of rw.R, mala.R, mmala.R, gmcrw.R, gmcmala.R and gmcmmala.R runs one Markov chain and saves its
## output in poissonlog_<sampler>.Rdata; summary.R computes the numbers reported in the tables
## (change the file name in load() to the sampler of interest).
## Run this script with the working directory set to this folder
## (example6-spatialGLMM/), e.g. setwd("path/to/geomc-jrssb/example6-spatialGLMM").

library(geommc)
library(invgamma)
library(condMVNorm)
source('S_mean_prop_pl.R')
source('log_target_pl.R')
source('log_target_neg_pl.R')
source('dlog_target_pl.R')
source('log_dens_mvn.R')
source('log_target_theta_2_pl.R')
source('log_target_theta_3_pl.R')
load('Rongelap.RData')
  x_scaled<-(Rongelap$coords[,1]-min(Rongelap$coords[,1]))/
    (max(Rongelap$coords[,1])-min(Rongelap$coords[,1]))
  y_scaled<-(Rongelap$coords[,2]-min(Rongelap$coords[,2]))/
    (max(Rongelap$coords[,2])-min(Rongelap$coords[,2]))
  ##build symmetric sigma for multivariate normal
  dots <- cbind(x_scaled, y_scaled)
  d <-as.matrix(dist(dots))
  Y_true <- Rongelap$data

theta = c(2,2,2) #(\sigma^2, \theta, \omega)
 sigma_true <- (exp(-theta[2] * d)+theta[3]) * theta[1]
N<-length(Y_true)
    theta_1_alpha<-2.04
  theta_1_beta<-2.08
  theta_2_alpha<-2.04
  theta_2_beta<-2.08
  theta_3_alpha<-2.04
theta_3_beta<-2.08
s.postmean=read.table('spostmean.txt')
S_hat=s.postmean$x
poissonlog_gmcmala <- function(Y_true,N,d,h,h_theta_2,h_theta_3,burn.in,niter){

  ###initialize theta
  theta_list<-theta
  ###initialize beta
  X<- as.matrix(rep(1,N),ncol=1)
  mu_beta <- 0
  sigma_beta_prior<-100*theta[1]*diag(length(mu_beta)) #has \sigma^2 in it
  sigma_beta_prior_U<-chol(sigma_beta_prior)
  sigma_beta_prior_inv<-chol2inv(sigma_beta_prior_U)
  sigma_beta_prior_inv_U<-chol(sigma_beta_prior_inv)
  beta<- mu_beta
  beta_list<-beta

  ##build symmetric sigma for multivariate normal
  sigma <- (exp(-(theta[2] * d))+theta[3]) * theta[1] #has \sigma^2 in it
      sigma_U <- chol(sigma)
    sigma_inv <- chol2inv(sigma_U)
    sigma_inv_U<-chol(sigma_inv)

  ###initialize S
  S<-log(Y_true)
  S_list <- S
  ar_S<-0
  ar_theta_2<-0
  ar_theta_3<-0
  sq.h<-sqrt(h)
  ptm=proc.time()
  for (iteration in 2:(burn.in + niter)) {
#   print(iteration)
    ###update S

mean.base=function(s) S_mean_prop(s,h,X,beta,sigma_inv)
var.base=function(s)  h*diag(N)
dens.base=function(sp,s) exp(geommc:::ldens_mvnormchol(sp, S_mean_prop(s,h,X,beta,sigma_inv), sq.h*diag(N)))
samp.base=function(s) S_mean_prop(s,h,X,beta,sigma_inv)+sq.h*rnorm(N)



   # S_hat<-optim(par=S,fn=log_target_neg,sigma_inv_U=sigma_inv_U,X=X,beta=beta,Y_true=Y_true,method='BFGS')[1]
    #S_hat <- unlist(S_hat)
    ####inverse of -fisher score
    fs <- diag(c(exp(S_hat))) + sigma_inv
    G_inv_U <- chol(fs)
    G <- chol2inv(G_inv_U)
    chol.G<-chol(G)
    mean.ap.tar=function(s) S_hat
var.ap.tar=function(s) G
dens.ap.tar=function(sp,s) exp(geommc:::ldens_mvnormchol(sp, S_hat, chol.G))
samp.ap.tar<-function(s,kk=1){
  return(S_hat+crossprod(chol.G,rnorm(N)))
}
    log.target2=function(s) log_target(s, sigma_inv_U, X,beta, Y_true)
    res=geomc(logp=list(log.target=log.target2, mean.base = mean.base,var.base= var.base,dens.base=dens.base,samp.base=samp.base,mean.ap.tar=mean.ap.tar,var.ap.tar=var.ap.tar,dens.ap.tar=dens.ap.tar,samp.ap.tar=samp.ap.tar), initial=S,n.iter=1, show.progress=FALSE)

    S <- as.vector(res$samples)
    ar_S<-ar_S+res$acceptance.rate
    S_list <- cbind(S_list, S)
    ###update beta
    new_sigma_beta_inv<-t(X)%*%sigma_inv%*%X+sigma_beta_prior_inv
    new_sigma_beta<-chol2inv(chol(new_sigma_beta_inv))
    beta <- as.vector(rmvnorm(1,
                              new_sigma_beta%*%(t(X)%*%sigma_inv%*%S+
                              sigma_beta_prior_inv%*%mu_beta),
                              new_sigma_beta))
    beta_list<-cbind(beta_list,beta)
    ####update theta[1]
    theta1_last<-theta[1]
    theta[1]<-rinvgamma(1,
                        shape=theta_1_alpha+N/2+length(beta)/2,
                        rate=theta_1_beta+
                          1/2*sum((sigma_inv_U%*%(S-X%*%beta))^2)*theta1_last+
                          1/2*sum((sigma_beta_prior_inv_U%*%(beta-mu_beta))^2)*theta1_last)
   ###update theta[2] RW
    sigma <-  (exp(-theta[2] * d)+theta[3]) * theta[1]
    sigma_U <- chol(sigma)
    sigma_inv <- chol2inv(sigma_U)
    sigma_inv_U<-chol(sigma_inv)

    log_theta_2_a <- log(theta[2])+ h_theta_2*rnorm(1)
    theta_2_a<-exp(log_theta_2_a)
    theta_a<-c(theta[1],theta_2_a,theta[3])
    sigma_a <- (exp(-theta_2_a * d)+theta[3]) * theta[1]
    sigma_a_U <- chol(sigma_a)
    sigma_a_inv <- chol2inv(sigma_a_U)
    sigma_a_inv_U<-chol(sigma_a_inv)
    lograte<- log_target_log_theta_2(theta_2_a,theta_2_alpha,theta_2_beta,
                                     S,X,beta,
                                     sigma_a_inv_U,sigma_a_U)-
      log_target_log_theta_2(theta[2],theta_2_alpha,theta_2_beta,
                             S,X,beta,
                             sigma_inv_U,sigma_U)
    if (lograte > 0 || log(runif(1)) < lograte){
        theta[2] <-theta_2_a
        ar_theta_2<-ar_theta_2+1
        sigma <-  (exp(-theta[2] * d)+theta[3]) * theta[1]
    sigma_U <- chol(sigma)
    sigma_inv <- chol2inv(sigma_U)
    sigma_inv_U<-chol(sigma_inv)
      }

   ###update theta[3] RW
    log_theta_3_a <- log(theta[3])+h_theta_3*rnorm(1)
    theta_3_a<-exp(log_theta_3_a)
    sigma_a <- (exp(-theta[2] * d)+theta_3_a) * theta[1]
    sigma_a_U <- chol(sigma_a)
    sigma_a_inv <- chol2inv(sigma_a_U)
    sigma_a_inv_U<-chol(sigma_a_inv)
    lograte<- log_target_log_theta_3(theta_3_a,theta_3_alpha,theta_3_beta,
                                     S,X,beta,
                                     sigma_a_inv_U,sigma_a_U)-
      log_target_log_theta_3(theta[3],theta_3_alpha,theta_3_beta,
                             S,X,beta,
                             sigma_inv_U,sigma_U)
    if (lograte > 0 || log(runif(1)) < lograte) {
        theta[3] <-theta_3_a
        ar_theta_3<-ar_theta_3+1
              sigma <-  (exp(-theta[2] * d)+theta[3]) * theta[1]
    sigma_U <- chol(sigma)
    sigma_inv <- chol2inv(sigma_U)
    sigma_inv_U<-chol(sigma_inv)
     }

    theta_list<-cbind(theta_list,theta)
    ##build symmetric sigma for multivariate normal
    sigma_beta_prior<-100*theta[1]*diag(length(beta))
    sigma_beta_prior_U<-chol(sigma_beta_prior)
    sigma_beta_prior_inv<-chol2inv(sigma_beta_prior_U)
    sigma_beta_prior_inv_U<-chol(sigma_beta_prior_inv)
  }
  time.taken=proc.time()-ptm
  return(list("time.taken"=time.taken,
    "S_list" = S_list,
    "beta_list"=beta_list,
    "theta_list"=theta_list,
    "ar_S"=ar_S/(niter+burn.in),
    "ar_theta_2"=ar_theta_2/(niter+burn.in),
    "ar_theta_3"=ar_theta_3/(niter+burn.in)
  ))
}

set.seed(3)
  res <- poissonlog_gmcmala(Y_true,N,d,h=0.0001,h_theta_2=0.2,h_theta_3=1,burn.in=1,niter=100000)
#print(c(res$ar_S,res$ar_theta_2,res$ar_theta_3))
  #plot(res$S_list[1,],type='l')
#rowMeans(res$S_list)
#rowMeans(res$theta_list)
#mean(res$beta_list)

save(res, file = 'poissonlog_gmcmala.Rdata')

