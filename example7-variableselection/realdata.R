# Real data (Example 7, Section S9 of the supplement).It analyzes the
# maize shoot apical meristem (SAM) data of Leiboff et al. (2015).
# The script reads two files that are not included in this repository because of their size:
#   `sam_markers.rds`, a sparse `dgCMatrix` of dimension 369 × 810,396 with the SNP markers 
# (minor allele coded 1, major allele 0, after removing duplicate SNPs and SNPs with minor 
#   allele frequency below 5%), and `log2vol.csv`, with the log SAM volume of the 369 inbred 
# lines in the column `log2vol`. The repeated runs at the end of the script use parallel computing
# (`makeCluster(20)`); the number of cores can be reduced.


library(geommc)

xx <- readRDS('sam_markers.rds')
y.data <- read.csv('log2vol.csv', header = TRUE)
yy <- y.data$log2vol

## R^2 of the linear model with the variables in 'model' (0 for the empty model)
rsq <- function(model) {
  if (length(model) == 0) return(0)
  summary(lm(yy ~ as.matrix(xx[, model])))$r.squared
}
report <- function(result) {
  cat("median model:", result$median.model, " R^2:", round(rsq(result$median.model), 4), "\n")
  cat("WAM:", result$wam, " R^2:", round(rsq(result$wam), 4), "\n")
}

## GMC1 with the default lambda and w
set.seed(3)
ptm <- proc.time()
result <- geomc.vs(X = xx, y = yy, n.iter = 100, model.summary = TRUE)
time.taken <- proc.time() - ptm
report(result)

## GMC1 with lambda = sqrt(m), w = m/p
set.seed(3)
ptm <- proc.time()
result <- geomc.vs(X = xx, y = yy, n.iter = 100, lam = sqrt(nrow(xx)), w = nrow(xx)/ncol(xx),
                   model.summary = TRUE)
time.taken <- proc.time() - ptm
report(result)

## GMC2 with the default lambda and w
set.seed(3)
ptm <- proc.time()
result <- geomc.vs(X = xx, y = yy, n.iter = 100, symm = FALSE, move.prob = c(0.4, 0.4, 0.2),
                   model.summary = TRUE)
time.taken <- proc.time() - ptm
report(result)

## GMC2 with lambda = sqrt(m), w = m/p
set.seed(3)
ptm <- proc.time()
result <- geomc.vs(X = xx, y = yy, n.iter = 1000, symm = FALSE, move.prob = c(0.4, 0.4, 0.2),
                   lam = sqrt(nrow(xx)), w = nrow(xx)/ncol(xx), model.summary = TRUE)
time.taken <- proc.time() - ptm
report(result)

## 50 repeated runs of GMC1 and GMC2 (lambda = sqrt(m), w = m/p)
library(foreach)
library(doParallel)

run_rep <- function(symm) {
  cl <- makeCluster(min(20, parallel::detectCores() - 1), outfile = "")
  registerDoParallel(cl)
  on.exit(stopCluster(cl))
  foreach(i = 1:50, .combine = rbind, .packages = "geommc", .export = c("xx", "yy", "rsq")) %dopar% {
    options(geommc.threads = 1)
    set.seed(i)
    result <- geomc.vs(X = xx, y = yy, n.iter = 100, symm = symm, move.prob = c(0.4, 0.4, 0.2),
                       lam = sqrt(nrow(xx)), w = nrow(xx)/ncol(xx), model.summary = TRUE)
    c(ar = result$acceptance.rate, med = length(result$median.model), WAM = length(result$wam),
      med.r.sq = rsq(result$median.model), wam.r.sq = rsq(result$wam))
  }
}
res.symm  <- run_rep(symm = TRUE)    # GMC1
res.asymm <- run_rep(symm = FALSE)   # GMC2
round(rbind(GMC1 = colMeans(res.symm), GMC2 = colMeans(res.asymm)), 4)