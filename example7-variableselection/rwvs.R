source('cal.lop.vs.R')

## Posterior mean of (beta_0, beta) under a given model (lam0 = 0),
## on the original scale; the same estimator rw.vs returns as beta.mean
beta_med <- function(X, y, model, lam = nrow(X) / ncol(X)^2) {
  p <- ncol(X)
  beta <- numeric(p + 1)
  model <- sort(as.integer(model))
  if (length(model) == 0) { beta[1] <- mean(y); return(beta) }
  xbar <- colMeans(X[, model, drop = FALSE])
  sdx  <- apply(X[, model, drop = FALSE], 2, sd)
  Xs   <- cbind(1, scale(X[, model, drop = FALSE], center = xbar, scale = sdx))
  b <- solve(crossprod(Xs) + lam * diag(c(0, rep(1, length(model)))), crossprod(Xs, y))
  beta[model + 1] <- b[-1] / sdx
  beta[1] <- b[1] - sum(b[-1] * xbar / sdx)
  beta
}
#' @param X matrix is without the intercept.
#' @param y The response vector of length \eqn{n}. No need to center or scale.
#' @param initial is the intial model (the set of active variables). Default: Null model.
#' @param burnin is the value of burnin. Default: 1.
#' @param symm indicates if the base density is of symmetric RW-MH. Default: True.
#' @param move.prob is the vector of ('addition', 'deletion', 'swap') move probabilities.
#' move.prob is used only when symm is set to False.
#' @param w The prior inclusion probability of each variable. Default: \eqn{sqrt(n)/p}.
#' @param lam The slab precision parameter. Default: \eqn{n/p^2}
#' as suggested by the theory of Li, Dutta, Roy (2023).
#' @return A list with components
#' \item{samples}{MCMC samples for the binary indicator variables returned as \eqn{p \times}n_iterations sparse matrix.}
#'\item{\code{acceptance.rate}}{The acceptance rate.}
#'\item{\code{median.model}}{The median probability model.}
#'\item{\code{beta.est}}{The posterior mean of beta (the p+1 vector c(intercept, regression coefficients)) conditional
#' on the median probability model.}
#'\item{\code{log.post}}{The log of the unnormalized marginal posterior density of the latent binary vector evaluated at the samples.}
rw.vs <- function(X,y,initial=NULL,n.iter=5000, burnin=1,symm=TRUE, move.prob=c(.4,.4,.2), w = sqrt(nrow(X))/ncol(X), lam = nrow(X)/ncol(X)^2){
  n <- length(y)
  p <- ncol(X)
  ys = scale(y)
  lar=log(move.prob[2]/move.prob[1])
  ldr=log(move.prob[1]/move.prob[2])
  xbar = colMeans(X)
    if(class(X)[1] == "dgCMatrix") {
    D = 1/sqrt(colMSD_dgc(X,xbar))
  }  else   {
    D = apply(X,2,sd)
    D = 1/D
  }

#  D = apply(X,2,sd)
 #  D = 1/D
   #Xty = D*as.numeric(crossprod(X,ys))
  logp.store <- numeric(n.iter)

  #gamma.store <- matrix(0,p,n.iter)
  gamma.store <- Matrix(0,nrow=p,ncol=n.iter,sparse=TRUE)
  ctr.accept <-0
   if(!is.null(initial)){ gamma.store[initial,1] <- 1}
  gammaprop <-numeric(p)
  logp.store[1] <- logp.old <-logp.u(initial,X,y,lam,w)
  if(symm){
    for (i in 1:(n.iter-1))
    {
    dimgam <- sum(gamma.store[,i])
    gammaprop <- gamma.store[,i]
    if (dimgam==0 || dimgam==p){
      index <- sample(x=p,size=1)
      gammaprop[index] <- 1-gammaprop[index]; # changed by one bit swap/add/del proposal
    }else{
      move.prob=c(0.5*c(p-dimgam,dimgam)/p,0.5) #add, del, swap prob vector
      move=sample.int(3,1,prob=move.prob)
      if(move==1){
      varout <- which(gammaprop==0)
      swapout <- sample(x=(p-dimgam),size=1) # position of randomly chosen excluded variable
      gammaprop[varout[swapout]] <- 1
    }else if(move==2){
      varin <- which(gammaprop==1)
      swapin <- sample(x=dimgam,size=1) # position of randomly chosen included variable
      gammaprop[varin[swapin]] <- 0
    } else{
      varin <- which(gammaprop==1)
      varout <- which(gammaprop==0)
      swapin <- sample(x=dimgam,size=1) # position of randomly chosen included variable
      swapout <- sample(x=(p-dimgam),size=1) # position of randomly chosen excluded variable
      gammaprop[varin[swapin]] <- 0
      gammaprop[varout[swapout]] <- 1
    }
      }
    logp.prop<- logp.u(which(gammaprop==1),X,ys,lam,w)
    log.rat = logp.prop - logp.old
    if (log(runif(1)) <= log.rat){
      gamma.store[,(i+1)] <- gammaprop; # accepting the move with prob MHratio
      logp.old <- logp.prop
      ctr.accept<-ctr.accept+1
    }else{
      gamma.store[,(i+1)]<- gamma.store[,i]
    }
    logp.store[i+1]<-logp.old
      }
  }else{
    for (i in 1:(n.iter-1))
    {
    dimgam <- sum(gamma.store[,i])
    gammaprop <- gamma.store[,i]
    if (dimgam==0 || dimgam==p){
      index <- sample(x=p,size=1);
      gammaprop[index] <- 1-gammaprop[index]; # changed by one bit swap/add/del proposal
      logp.prop<- logp.u(which(gammaprop==1),X,ys,lam,w)
      if (dimgam==0){log.rat = logp.prop - logp.old +log(p)+lar }else{
         log.rat = logp.prop - logp.old+log(p)+ldr}
          }else{
      move=sample.int(3,1,prob=move.prob)
      if(move==1){
      varout <- which(gammaprop==0)
      swapout <- sample(x=(p-dimgam),size=1) # position of randomly chosen excluded variable
      gammaprop[varout[swapout]] <- 1
      logp.prop<- logp.u(which(gammaprop==1),X,ys,lam,w)
      log.rat = logp.prop - logp.old +log(p-dimgam)- log(dimgam+1) +lar
    }else if(move==2){
      varin <- which(gammaprop==1)
      swapin <- sample(x=dimgam,size=1) # position of randomly chosen included variable
      gammaprop[varin[swapin]] <- 0
      logp.prop<- logp.u(which(gammaprop==1),X,ys,lam,w)
      log.rat = logp.prop - logp.old +log(dimgam)- log(p-dimgam+1) +ldr
    } else{
      varin <- which(gammaprop==1)
      varout <- which(gammaprop==0)
      swapin <- sample(x=dimgam,size=1) # position of randomly chosen included variable
      swapout <- sample(x=(p-dimgam),size=1) # position of randomly chosen excluded variable
      gammaprop[varin[swapin]] <- 0
      gammaprop[varout[swapout]] <- 1
      logp.prop<- logp.u(which(gammaprop==1),X,ys,lam,w)
      log.rat = logp.prop - logp.old
    }
          }
    if (log(runif(1)) <= log.rat){
      gamma.store[,(i+1)] <- gammaprop; # accepting the move with prob MHratio
      logp.old <- logp.prop
      ctr.accept<-ctr.accept+1
    }else{
      gamma.store[,(i+1)]<- gamma.store[,i]
    }
    logp.store[i+1]<-logp.old
      }
  }
     med.model<-which(rowMeans(gamma.store[,-c(1:burnin)])>0.5)
    if(length(med.model)==0){
      beta.est<-numeric((p+1))
      beta.est[1] <- mean(y)
    }else{
     x.est <- cbind(rep(1, n), scale(X[, med.model], center = xbar[med.model], scale = 1/D[med.model]))
     beta <- solve(crossprod(x.est) + lam*diag(c(0, rep(1, length(med.model)))), crossprod(x.est, y))
     beta.est<-numeric(p)
     beta.est[med.model]<-beta[-1] * D[med.model]
     beta.est <- c(beta[1]-sum(beta[-1]*xbar[med.model]*D[med.model]),beta.est)
     }

  return(list(acceptance.rate=ctr.accept/n.iter,samples=gamma.store,median.model=med.model,log.p=logp.store,beta.mean=beta.est))
}

