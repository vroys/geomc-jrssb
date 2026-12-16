library(cubature)
library(mcmcse)
library(matrixcalc)
library(mlbench)

pima=data(PimaIndiansDiabetes2)

pima=PimaIndiansDiabetes2
#pima=subset(pima,select=-c(insulin,pressure,triceps,age))
#pima=pima[!is.na(pima$mass) & !is.na(pima$glucose),]

 pima=subset(pima,select=-insulin)
 pima=pima[!is.na(pima$triceps) & !is.na(pima$pressure) & !is.na(pima$mass) & !is.na(pima$glucose),]
#pima=pima[!is.na(pima$triceps) & !is.na(pima$pressure) & !is.na(pima$mass) & !is.na(pima$glucose),]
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
p=dim(X)[2]
mu0=rep(0,p)##prior mean
Q0=10^3*diag(p) ##prior covariance matrix
chol.Q0=chol(Q0)
Q0inv=chol2inv(chol.Q0)
sig.mat <- chol2inv(chol(t(X)%*%W%*%X +Q0inv))
ldens_mvnorm=function(y,mean,sig){
  pp=length(y)
R = chol(sig)
z = backsolve(R,y-mean,transpose=TRUE)
return(-sum(log(diag(R)))-0.5*sum(z^2)-0.5*pp*log(2 *pi))
}

bc = function(mu1, mu2, sig1, sig2){
    if(length(mu1) >1){
    sig = 0.5*(sig1+sig2)
    R = chol(sig)
    z = backsolve(R,mu1-mu2,transpose=T)
    prod=exp(-sum(z^2)/8-0.5*(log(det(sig))-0.5*(log(det(sig1))+log(det(sig2)))))
    }else{
      prod=exp(-(mu1-mu2)^2/(4*(sig1+sig2))-0.5*(log(sig1+sig2)-(log(2*sqrt(sig1*sig2)))))
      }
        return(unname(cbind(prod,acos(prod))))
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

log_psi=function(beta){
  xbet=X%*%beta
  logp=ifelse(xbet<0,xbet-log1p(exp(xbet)),-log1p(exp(-xbet)))
  logq=ifelse(xbet<0,-log1p(exp(xbet)),-xbet-log1p(exp(-xbet)))
  return(sum(logp[y.obs==1])+sum(logq[y.obs==0]) -
    0.5 * sum(backsolve(chol.Q0,beta-mu0,transpose=T)^2))
}

mu_g=bethat
sig_g=sig.mat
chol.sigg=chol(sig_g)

dens_g=function(y,x) exp(ldens_mvnorm(y, bethat, sig_g)) #dmvnorm(y, bethat, sig_g)
#this is g(y|x); note that it's written as a function of x although it's not
samp_g<-function(x,kk=1){
  return(bethat+crossprod(chol.sigg,rnorm(d)))
}
dlog_psi=function(beta){
  xbet=as.numeric(X%*%beta)
  xi=exp(ifelse(xbet<0,xbet-log1p(exp(xbet)),-log1p(exp(-xbet))))
  return(t(X)%*%(y.obs-xi)-Q0inv%*%(beta-mu0))
}

negd3log_psi=function(beta,j){
  xbet=as.numeric(X%*%beta)
  xi=exp(ifelse(xbet<0,xbet-log1p(exp(xbet)),-log1p(exp(-xbet))))
  lam=xi*(1-xi)*(1-2*xi)*X[,j]
  return(t(X)%*%matrix(lam*c(X),nc=p))
}
sig_f=function(beta){
  xbet=as.numeric(X%*%beta)
  xi=exp(ifelse(xbet<0,xbet-log1p(exp(xbet)),-log1p(exp(-xbet))))
  sq.lam=sqrt(xi*(1-xi))
  return(chol2inv(chol(crossprod(matrix(sq.lam*c(X),nc=p))+Q0inv)))
}


mu_f=function(beta,ginvb){
   trdtm=rowSums(sapply(seq(1,d), function(j)
  {
    aa=ginvb%*%negd3log_psi(beta,j)%*%ginvb
    return(aa[,j])
  }))
  tr.vec=sapply(seq(1,d), function(j) sum(diag(ginvb%*%negd3log_psi(beta,j))))
  frdtm=rowSums(ginvb%*%diag(tr.vec))
  return(beta + h*ginvb%*%dlog_psi(beta)/2-h*trdtm+h*frdtm/2)
}
dens_f=function(y,beta,ginvb){
  trdtm=rowSums(sapply(seq(1,d), function(j)
  {
    aa=ginvb%*%negd3log_psi(beta,j)%*%ginvb
    return(aa[,j])
  }))
  tr.vec=sapply(seq(1,d), function(j) sum(diag(ginvb%*%negd3log_psi(beta,j))))
  frdtm=rowSums(ginvb%*%diag(tr.vec))
  return(exp(ldens_mvnorm(y, beta + h*ginvb%*%dlog_psi(beta)/2-h*trdtm+h*frdtm/2, h*ginvb)))
  }
samp_f=function(beta,ginvb){
  trdtm=rowSums(sapply(seq(1,d), function(j)
  {
    aa=ginvb%*%negd3log_psi(beta,j)%*%ginvb
    return(aa[,j])
  }))
  tr.vec=sapply(seq(1,d), function(j) sum(diag(ginvb%*%negd3log_psi(beta,j))))
  frdtm=rowSums(ginvb%*%diag(tr.vec))
  return(beta + h*ginvb%*%dlog_psi(beta)/2-h*trdtm+h*frdtm/2+crossprod(chol(h*ginvb),rnorm(d)))
  }

set.seed(3)
p=length(bethat)
mu0=rep(0,p)
dd=length(mu0)
n_iter = 100000
h=2
initial= mu0
  ctr_accep =0
  d=dd=length(mu0)
    samps = matrix(NA,nrow=dd,ncol=n_iter)
    curr = initial # Initial value
    eps = .5
a=1
k=1
ptm=proc.time()
  ginvb_c=sig_f(curr)
  calc=matrix(unlist(lapply(seq(1,k),function(ii) bc(mu_f(curr,ginvb_c),mu_g[seq((ii-1)*dd+1,ii*dd)],h*ginvb_c,sig_g[,seq((ii-1)*dd+1,ii*dd)]))), ncol = 2, byrow = TRUE)
        prod_c=calc[,1]
        theta_c=calc[,2]
        for (i in 1:n_iter) {
          proposed = as.vector(samp_phi(a,curr,prod_c,theta_c,eps,dens_f,dens_g,samp_f,samp_g,ginvb_c))
          ginvb_p=sig_f(proposed)
          calc=matrix(unlist(lapply(seq(1,k),function(ii) bc(mu_f(proposed,ginvb_p),mu_g[seq((ii-1)*dd+1,ii*dd)],h*ginvb_p,sig_g[,seq((ii-1)*dd+1,ii*dd)]))), ncol = 2, byrow = TRUE)
            prod_p=calc[,1]
            theta_p=calc[,2]
                                        #print((1+prod_p^2)/(1-prod_p^2))
            logr = log_psi(proposed)+log_phi(a,curr,proposed,prod_p,theta_p,eps,dens_f,dens_g,ginvb_p)-log_psi(curr)-log_phi(a,proposed,curr,prod_c,theta_c,eps,dens_f,dens_g,ginvb_c)
            if (logr >=0 || log(runif(1)) < logr) {
              curr = proposed
              ginvb_c=ginvb_p
                prod_c=prod_p
                theta_c=theta_p
                ctr_accep = ctr_accep+1
            }
            samps[,i] = curr
        }
result=list(samples=t(samps),acceptance.rate=ctr_accep/n_iter)
tm=proc.time() -ptm

