## Example 6 (Bayesian spatial GLMM, Rongelap data): Table 3 and Table S8.
## Each of rw.R, mala.R, mmala.R, gmcrw.R, gmcmala.R and gmcmmala.R runs one Markov chain and saves its
## output in poissonlog_<sampler>.Rdata; summary.R computes the numbers reported in the tables
## (change the file name in load() to the sampler of interest).
## Run this script with the working directory set to this folder
## (example6-spatialGLMM/), e.g. setwd("path/to/geomc-jrssb/example6-spatialGLMM").

library(geommc)
library(invgamma)
library(condMVNorm)
source('S_mean_prop_mmala_pl.R')
source('S_var_prop_mmala_pl.R')
source('log_target_pl.R')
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

 h=0.5;h_theta_2=0.2;h_theta_3=1;burn.in=1;niter=100000

set.seed(3)

theta = c(2,2,2) #(\sigma^2, \theta, \omega)
# sigma_true <- (exp(-theta[2] * d)+theta[3]) * theta[1]
N<-length(Y_true)
    theta_1_alpha<-2.04
  theta_1_beta<-2.08
  theta_2_alpha<-2.04
  theta_2_beta<-2.08
  theta_3_alpha<-2.04
theta_3_beta<-2.08
s.postmean=read.table('spostmean.txt')
S_hat=s.postmean$x


#poissonlog_gmcmmala <- function(Y_true,N,d,h,h_theta_2,h_theta_3,burn.in,niter){
 # h=h
bc = function(mu1, mu2, sig1, sig2){
  if(length(mu1) >1){
    sig = 0.5*(sig1+sig2)
    R1 = chol(sig1)
    R2 = chol(sig2)
    R = chol(sig)
    z = backsolve(R,mu1-mu2,transpose=T)
    prod=exp(-sum(z^2)/8-(sum(log(diag(R)))-0.5*(sum(log(diag(R1)))+sum(log(diag(R2))))))
    }else{
      prod=exp(-(mu1-mu2)^2/(4*(sig1+sig2))-0.5*(log(sig1+sig2)-(log(2*sqrt(sig1*sig2)))))
      }
        return(unname(cbind(prod,acos(pmin(pmax(prod,0),1.0)))))
}
#h(x|curr) with prod_curr #this returns a vector of length k
dens_h=function(x,curr,prod,dens_f,dens_g,ginvb){
  kk=length(prod)
  val=numeric(kk)
 # val[prod==1]=log(dens_f(x,curr))
  ind.j=which(prod<1)
  val[ind.j]=(sqrt(dens_g(x,curr)[ind.j]) - prod[ind.j]*sqrt(dens_f(x,curr,ginvb)))^2/(1-prod[ind.j]^2)
    return(val)
}
#sample from u(.|curr)
samp_u = function(curr,prod,kk=1,samp_f,samp_g,ginvb){
    if(runif(1)<=1/(1+prod[kk]^2)) return(samp_g(curr,kk))
    else return(samp_f(curr,ginvb))
}
#sample from h(.|curr)#is called only if prod[kk]<1
samp_h = function(curr,prod,kk=1,dens_f,dens_g,samp_f,samp_g,ginvb){
    success <- FALSE
    while (!success) {
          #M= (1+prod^2)/(1-prod^2)
            x=samp_u(curr,prod,kk,samp_f,samp_g,ginvb)
            success <- log(runif(1)) < log(dens_h(x,curr,prod,dens_f,dens_g,ginvb)[kk])+log(1-prod[kk]^2)-log(dens_g(x,curr)[kk]+ prod[kk]^2*dens_f(x,curr,ginvb))
  }
  return(x)
}

#log_phi(x|curr)
log_phi = function(a,x,curr,prod,theta,eps,dens_f,dens_g,ginvb){
  kk=length(a)
  val=numeric(kk)
  if(eps==1){
    val=log(prod^2*dens_f(x,curr,ginvb)+(1-prod^2)*dens_h(x,curr,prod,dens_f,dens_g,ginvb))
    } else{
      coef=(cos(eps*theta))^2
      val=log(coef*dens_f(x,curr,ginvb)+(1-coef)*dens_h(x,curr,prod,dens_f,dens_g,ginvb))
    }
  return(sum(a*val))
}
#sample from phi(|curr)
samp_phi = function(a,curr,prod,theta,eps,dens_f,dens_g,samp_f,samp_g,ginvb){
  kk=length(a)
  s.a=1
  if(kk>1){
    s.a=sample.int(kk,1,prob=a)
    }
    if(prod[s.a]==1){
        return(samp_f(curr,ginvb))
            }else{
    if(eps==1){
        u = runif(1)
        if(u<=prod[s.a]^2){
            return(samp_f(curr,ginvb))
        }else
        {return(samp_h(curr,prod,s.a,dens_f,dens_g,samp_f,samp_g,ginvb))
            }
    }else{
        coef=(cos(eps*theta[s.a]))^2
        u = runif(1)
        if(u<=coef){
          return(samp_f(curr,ginvb))
        }else{
          return(samp_h(curr,prod,s.a,dens_f,dens_g,samp_f,samp_g,ginvb))
          }
    }
    }
}

log_psi=function(s) log_target(s, sigma_inv_U, X,beta, Y_true)

mu_g= S_hat
#theta.mean=c(1.833048,12.369549,1.958616)
 # sigma <- (exp(-(theta.mean[2] * d))+theta.mean[3]) * theta.mean[1] #has \sigma^2 in it
 #     sigma_U <- chol(sigma)
#sigma_inv <- chol2inv(sigma_U)


dens_g=function(sp,s) exp(geommc:::ldens_mvnormchol(sp, S_hat, chol.GG))
samp_g<-function(s,kk=1){
  return(S_hat+crossprod(chol.GG,rnorm(N)))
}

sig_f=function(s,sigma_inv)  S_var_prop_mmala(s,sigma_inv)
mu_f=function(s, G) S_mean_prop_mmala(s,G)

dens_f=function(sp,s,G){
          delog1<-dlog_target(s, Y_true, X,beta, sigma_inv)
  delog3<--exp(s)
  mean <- s + 0.5*h*G %*% delog1 -h*0.5*G%*%(delog3*diag(G))
chol.G<-chol(G)
          return(exp(geommc:::ldens_mvnormchol(sp, mean, sq.h*chol.G)))
          }
samp_f=function(s,G){
            delog1<-dlog_target(s, Y_true, X,beta, sigma_inv)
          delog3<--exp(s)
          chol.G<-chol(G)
  mean <- s + 0.5*h*G %*% delog1 -h*0.5*G%*%(delog3*diag(G))
          return(mean+sq.h*crossprod(chol.G,rnorm(N)))
  }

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
  eps = .5
a=1
  k=1
  dd=N
  ptm=proc.time()
  for (iteration in 2:(burn.in + niter)) {
#   print(iteration)
    ###update S
   ####inverse of -fisher score
     fs <- diag(c(exp(S_hat))) + sigma_inv
    G_inv_U <- chol(fs)
    G <- chol2inv(G_inv_U)
    chol.GG<-chol(G)
    sig_g=G

  ginvb_c=sig_f(S,sigma_inv)
     calc=matrix(unlist(lapply(seq(1,k),function(ii) bc(mu_f(S,ginvb_c),mu_g[seq((ii-1)*dd+1,ii*dd)],ginvb_c,sig_g[,seq((ii-1)*dd+1,ii*dd)]))), ncol = 2, byrow = TRUE)
        prod_c=calc[,1]
        theta_c=calc[,2]
          proposed = as.vector(samp_phi(a,S,prod_c,theta_c,eps,dens_f,dens_g,samp_f,samp_g,ginvb_c))
          ginvb_p=sig_f(proposed,sigma_inv)
            calc=matrix(unlist(lapply(seq(1,k),function(ii) bc(mu_f(proposed,ginvb_p),mu_g[seq((ii-1)*dd+1,ii*dd)],ginvb_p,sig_g[,seq((ii-1)*dd+1,ii*dd)]))), ncol = 2, byrow = TRUE)
            prod_p=calc[,1]
            theta_p=calc[,2]
                                        #print((1+prod_p^2)/(1-prod_p^2))
            logr = log_psi(proposed)+log_phi(a,S,proposed,prod_p,theta_p,eps,dens_f,dens_g,ginvb_p)-log_psi(S)-log_phi(a,proposed,S,prod_c,theta_c,eps,dens_f,dens_g,ginvb_c)
            if (logr >=0 || log(runif(1)) < logr) {
              S = proposed
                 ar_S<-ar_S+1
            }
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
#return(
## list("time.taken"=time.taken,
##     "S_list" = S_list,
##     "beta_list"=beta_list,
##     "theta_list"=theta_list,
##     "ar_S"=ar_S/(niter+burn.in),
##     "ar_theta_2"=ar_theta_2/(niter+burn.in),
##     "ar_theta_3"=ar_theta_3/(niter+burn.in)
##     ))
res <-list("time.taken"=time.taken,
    "S_list" = S_list,
    "beta_list"=beta_list,
    "theta_list"=theta_list,
    "ar_S"=ar_S/(niter+burn.in),
    "ar_theta_2"=ar_theta_2/(niter+burn.in),
    "ar_theta_3"=ar_theta_3/(niter+burn.in)
  )

#}

#  res <- poissonlog_gmcmmala(Y_true,N,d,h=0.5,h_theta_2=0.2,h_theta_3=1,burn.in=1,niter=100000)
#print(c(res$ar_S,res$ar_theta_2,res$ar_theta_3))
  #plot(res$S_list[1,],type='l')
#rowMeans(res$S_list)
#rowMeans(res$theta_list)
#mean(res$beta_list)

save(res, file = 'poissonlog_gmcmmala.Rdata')

