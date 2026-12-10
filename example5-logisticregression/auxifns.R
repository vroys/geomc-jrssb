###log of multivariate normal density
ldens_mvnorm=function(y,mean,sig){
  pp=length(y)
R = chol(sig)
z = backsolve(R,y-mean,transpose=TRUE)
return(-sum(log(diag(R)))-0.5*sum(z^2)-0.5*pp*log(2 *pi))
}
###log of multivariate normal density when cholesky factor of sig is given
ldens_mvnormchol=function(y,mean,chol.sig){
  pp=length(y)
z = backsolve(chol.sig,y-mean,transpose=TRUE)
return(-sum(log(diag(chol.sig)))-0.5*sum(z^2)-0.5*pp*log(2 *pi))
}
####calculate msjd for MC output## mat is npara times niter matrix
msejd<-function(mat){
    if(is.matrix(mat)==FALSE){
        niter<-length(mat)
    mat.i.1<-mat[2:niter]
    mat.i<-mat[1:(niter-1)]
    dist<-sum((mat.i.1-mat.i)^2)/(niter-1)
  }
    else {
      niter=ncol(mat)
  mat.i.1<-mat[,2:niter]
  mat.i<-mat[,1:(niter-1)]
  dist<-sum((mat.i.1-mat.i)^2)/(niter-1)
  }
  return(dist)
}
##calculates Bhattacharya coefficient <sqrt(f), sqrt(g) > between f= N_d(mu1, sig1) and g=N_d(mu2, sig2)
 ## exp(-(mu1-mu2)'sig^{-1}(mu1-mu2)/8-.5*(log|sig|-.5(log(|sig1|+log(|sig2|)))))
#https://en.wikipedia.org/wiki/Bhattacharyya_distance#:~:text=In%20statistics%2C%20the%20Bhattacharyya%20distance,two%20statistical%20samples%20or%20populations.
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
        return(unname(cbind(prod,acos(prod))))
}
#cmpute prod_curr= <f(y|curr), g(y|curr)> and \theta_curr
thet=function(k,curr,imp,dens_f,dens_g,samp_f,samp_g){
  curr=curr
  prod=numeric(k)
  if(!imp[1]){
    prod=sapply(seq(1,k),function(i) divonne(function(y) sqrt(dens_g(y,curr)[i]*dens_f(y,curr)), lower=rep(-Inf,length(curr)), upper=rep(Inf,length(curr)),absTol = 1e-2)$integral)
  }else{
    if(imp[3]){
      samp.store= matrix(unlist(lapply(seq(1,imp[2]),function(ii) samp_f(curr))), ncol = imp[2])
      imp.store=apply(samp.store,2,function (y) sqrt(dens_g(y,curr)/dens_f(y,curr)))
      imp.store=imp.store%>%replace(is.infinite(.),0)%>%replace(is.na(.),0)
      if(k>1){
        prod=rowMeans(imp.store)
      }else{
        prod=mean(imp.store)
      }
    }else{
      samp.store=lapply(seq(1,k),function(jj) lapply(seq(1,imp[2]),function(ii) samp_g(curr,kk=jj)))
      for(j in 1:k){
         imp.store=apply(matrix(unlist(samp.store[[j]]), ncol = imp[2]),2,function (y) sqrt(dens_f(y,curr)/dens_g(y,curr)[j]))
      imp.store=imp.store%>%replace(is.infinite(.),0)%>%replace(is.na(.),0)
        prod[j]=mean(imp.store)
      }
    }
    }
  return(unname(cbind(prod,acos(prod))))
}
## thet=function(k,curr){
##   curr=curr
##   prod=sapply(seq(1,k),function(i) divonne(function(y) sqrt(dens_g(y,curr)[i]*dens_f(y,curr)), lower=rep(-Inf,length(curr)), upper=rep(Inf,length(curr)),absTol = 1e-2)$integral)
##   return(unname(cbind(prod,acos(prod))))
## }
 ##  prod=numeric(k)
 ## for(i in 1:k){
 ##    integrand = function(y) sqrt(dens_g(y,curr)[i]*dens_f(y,curr))
 ##    prod[i]=divonne(integrand, lower=rep(-Inf,length(curr)), upper=rep(Inf,length(curr)),absTol = 1e-2)$integral
 ##    ##prod=vegas(integrand, lower=rep(-Inf,length(curr)), upper=rep(Inf,length(curr)),absTol = 1e-1)$integral
 ##    ##prod=integrate(integrand, -Inf, Inf,curr=curr)$value #dist between sqrt f and sqrt g
 ##    }
#h(x|curr) with prod_curr #this returns a vector of length k
dens_h=function(x,curr,prod,dens_f,dens_g){
  kk=length(prod)
  val=numeric(kk)
 # val[prod==1]=log(dens_f(x,curr))
  ind.j=which(prod<1)
  val[ind.j]=(sqrt(dens_g(x,curr)[ind.j]) - prod[ind.j]*sqrt(dens_f(x,curr)))^2/(1-prod[ind.j]^2)
    return(val)
}
#sample from u(.|curr)
samp_u = function(curr,prod,kk=1,samp_f,samp_g){
    if(runif(1)<=1/(1+prod[kk]^2)) return(samp_g(curr,kk))
    else return(samp_f(curr))
}
#sample from h(.|curr)#is called only if prod[kk]<1
samp_h = function(curr,prod,kk=1,dens_f,dens_g,samp_f,samp_g){
    success <- FALSE
    while (!success) {
          #M= (1+prod^2)/(1-prod^2)
            x=samp_u(curr,prod,kk,samp_f,samp_g)
            success <- log(runif(1)) < log(dens_h(x,curr,prod,dens_f,dens_g)[kk])+log(1-prod[kk]^2)-log(dens_g(x,curr)[kk]+ prod[kk]^2*dens_f(x,curr))
  }
  return(x)
}

#log_phi(x|curr)
log_phi = function(a,x,curr,prod,theta,eps,dens_f,dens_g){
  kk=length(a)
  val=numeric(kk)
  if(eps==1){
    val=log(prod^2*dens_f(x,curr)+(1-prod^2)*dens_h(x,curr,prod,dens_f,dens_g))
    } else{
      coef=(cos(eps*theta))^2
      val=log(coef*dens_f(x,curr)+(1-coef)*dens_h(x,curr,prod,dens_f,dens_g))
    }
  return(sum(a*val))
}
#sample from phi(|curr)
samp_phi = function(a,curr,prod,theta,eps,dens_f,dens_g,samp_f,samp_g){
  kk=length(a)
  s.a=1
  if(kk>1){
    s.a=sample.int(kk,1,prob=a)
    }
    if(prod[s.a]==1){
        return(samp_f(curr))
            }else{
    if(eps==1){
        u = runif(1)
        if(u<=prod[s.a]^2){
            return(samp_f(curr))
        }else
        {return(samp_h(curr,prod,s.a,dens_f,dens_g,samp_f,samp_g))
            }
    }else{
        coef=(cos(eps*theta[s.a]))^2
        u = runif(1)
        if(u<=coef){
          return(samp_f(curr))
        }else{
          return(samp_h(curr,prod,s.a,dens_f,dens_g,samp_f,samp_g))
          }
    }
    }
}
genfvargmean=function(log_psi,initial,dd){
out<-metrop(log_psi,initial,nbatch=1,blen=500,scale=2.38/sqrt(dd))
if(out$accept >= 0.2 && out$accept <= 0.7){
out1<-metrop(out,nbatch=1,blen=4500)
return(list(sig_f=2.38^2/dd,mu_g=(out$blen*out$batch+out1$blen*out1$batch)/(out$blen+out1$blen)))
}else if(out$accept>0.7){
for(i in 1:10){
sc=2.38/sqrt(dd)/2^i
out<-metrop(log_psi,initial,nbatch=1,blen=500,scale=sc)
if(out$accept <= 0.7){
out1<-metrop(out,nbatch=1,blen=4500,scale=sc)
return(list(sig_f=sc^2,mu_g=(out$blen*out$batch+out1$blen*out1$batch)/(out$blen+out1$blen)))
}
}
out1<-metrop(out,nbatch=1,blen=4500,scale=sc)
return(list(sig_f=sc^2,mu_g=(out$blen*out$batch+out1$blen*out1$batch)/(out$blen+out1$blen)))
}else{
for(i in 1:10){
sc=2^i*2.38/sqrt(dd)
out<-metrop(log_psi,initial,nbatch=1,blen=500,scale=sc)
if(out$accept >= 0.2){
out1<-metrop(out,nbatch=1,blen=4500,scale=sc)
return(list(sig_f=sc^2,mu_g=(out$blen*out$batch+out1$blen*out1$batch)/(out$blen+out1$blen)))
}
}
out1<-metrop(out,nbatch=1,blen=4500,scale=sc)
return(list(sig_f=sc^2,mu_g=(out$blen*out$batch+out1$blen*out1$batch)/(out$blen+out1$blen)))
}
}
checkFuncArgs <- function(func, args) {
  if(!inherits(func, 'function')) {
    return(FALSE)
  }
  func.args <- formals(func)
  if(length(func.args) != length(args)) {
    return(FALSE)
  }
#  if(!all(names(func.args) == args)) {
 #   return(FALSE)
 # }
  return(TRUE)
}
