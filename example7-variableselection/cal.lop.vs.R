#' @description  Calculates the log-unnormalized posterior probability of a model.
#' @param model The indices of active variables
#' @param X The \eqn{n\times p} covariate matrix without intercept. The following classes are supported:
#' \code{matrix} and \code{dgCMatrix}. Every care is taken not to make copies of this (typically)
#' giant matrix. No need to center or scale this matrix manually. Scaling is performed implicitly and
#' regression coefficient are returned on the original scale.
#' @param w The prior inclusion probability of each variable.
#' @param lam The slab precision parameter.
#' @return The log-unnormalized posterior probability of the model.
logp.u <- function(model,X,y,lam,w)
{

  if(is.logical(model)) model = which(model);

  model = as.integer(model)

  n = nrow(X)
  logw = log(w/(1-w))

  p0 = length(model)
  if(p0 == 0)
    return(-0.5*(n-1)*log(n-1))

 ys = scale(y)
x.g = scale(X[,model,drop=FALSE])
  xtx = crossprod(x.g) + diag(x = lam,nrow = p0)

  R = chol(xtx)

  z = backsolve(R,crossprod(x.g,ys),transpose = T)

  logp = 0.5*p0*log(lam) - sum(log(diag(R))) - 0.5*(n-1)*log(sum(ys^2) - sum(z^2)) + p0*logw

  return(logp)
}
