# geomc-jrssb

R code to reproduce the numerical results in

> Roy, V. A geometric approach to informed MCMC sampling. *Journal of the Royal Statistical Society Series B* (minor revision invited).

The geometric Metropolis–Hastings algorithms of the paper are implemented in the R package
[**geommc**](https://CRAN.R-project.org/package=geommc) (version 1.4.0 or later), which is used throughout this
repository. Some examples also use custom implementations of the samplers, which are included here.

## Requirements

* R (≥ 4.1)
* The CRAN package **geommc** (≥ 1.4.0):

  ```r
  install.packages("geommc")
  ```

* Other CRAN packages used by the scripts:

  ```r
  install.packages(c("mcmcse", "MASS", "Matrix", "mvtnorm", "cubature", "mlbench", "broom",
                     "matrixcalc", "magrittr", "mcmc", "invgamma", "condMVNorm", "pracma",
                     "ggplot2", "gridExtra", "ggeasy", "tidyr", "patchwork"))
  ```

  (`grid` and `compiler` are part of base R.)

## Repository structure

```
geomc-jrssb/
├── common/                      # samplers shared by several examples
│   ├── rw.R                     #   random walk Metropolis
│   ├── indmh.R                  #   independence Metropolis-Hastings
│   ├── mala.R                   #   MALA
│   └── mixturemh.R              #   mixture MH (random walk + independence proposals)
├── example1-normaltarget/       # Example 1
├── example2-tdistribution/      # Example 2
├── example3-mixturemodel/       # Example 3
├── example4-sixmode/            # Example 4
├── example5-logisticregression/ # Example 5 (Pima Indian and German Credit data)
├── example6-spatialGLMM/        # Example 6 (Rongelap data)
└── example7-variableselection/  # Example 7
```

## How to run

Each script is meant to be run from top to bottom in a fresh R session **with the working directory set to its
own folder**, for example

```r
setwd("path/to/geomc-jrssb/example3-mixturemodel")
source("globalvslocal.R")
```

Shared samplers are loaded with relative paths (`source("../common/rw.R")`), and figures are written as PDF files
to the same folder. Random seeds are set in the scripts. Running times (and hence the time-normalized quantities
in the tables) depend on the machine.

## Where each result is produced

| Result in the paper | Folder | Script |
|---|---|---|
| Figure 3 | `example2-tdistribution` | `codes.R` (end of file: `cauchypropwithepsx2.pdf`, `cauchypropwithepsx7.pdf`) |
| Figure 4 | `example3-mixturemodel` | `globalvslocal.R` (end of file: `contour_chains.pdf`) |
| Figure 5 | `example4-sixmode` | `sixmode.R` (see the comment above the plotting command) |
| Table 1 | `example3-mixturemodel` | `globalvslocal.R` (d = 2, weights (0.5, 0.5)) |
| Table 2 | `example5-logisticregression` | `logisticcodes.R` |
| Table 3 | `example6-spatialGLMM` | `rw.R`, `mala.R`, `mmala.R`, `gmcrw.R`, `gmcmala.R`, `gmcmmala.R`, then `summary.R` |
| Table 4 | `example7-variableselection` | `iid.R`, `compsymm.R`, `ar.R`, `factor.R`, `extreme.R` with `Rsquared <- 0.9` |
| Figure S2 | `example1-normaltarget` | `codes.R` |
| Figure S3 | `example1-normaltarget` | `codes.R` (end of file: `examp1propwitheps.pdf`) |
| Figures S4, S5 | `example2-tdistribution` | `codes.R` |
| Figure S6 | `example3-mixturemodel` | `proposalplots.R` (`mixprop.pdf`) |
| Tables S1–S3 | `example3-mixturemodel` | `globalvslocal.R` (see the settings at the top of the file) |
| Table S4, Figure S8 | `example4-sixmode` | `sixmode.R` |
| Table S5 | `example5-logisticregression` | `logisticcodes.R` (autocorrelations at the end of the file) |
| Tables S6, S7 | `example5-logisticregression` | `germancredit.R` |
| Table S8 | `example6-spatialGLMM` | the six sampler scripts, then `summary.R` |
| Tables S9, S10 | `example7-variableselection` | the five design scripts with `Rsquared <- 0.75` (Table S9) and `Rsquared <- 0.6` (Table S10) |

Figures 1 and 2 are diagrams drawn in LaTeX (TikZ) and do not involve any computation.

## Notes on the individual examples

**Example 3 (mixture of normals).** The results for the different dimensions and numbers of mixture components
are obtained by choosing the value of `d`, setting the variable `use_three_component` to `TRUE` or `FALSE`, choosing
the mixture weights `mix.wt`, and using the corresponding dimension-dependent scaling of the local proposals,
`rw_sig` (and the MALA step size `stepsize`), as indicated in the comments at the top of `globalvslocal.R`.
Figure S6 is produced by `proposalplots.R`. The parallel tempering sampler is in `pt.R`.

**Example 4 (six-mode target).** Figure 5 and Figure S8 (`six.marg.geom.y.rwingibbs.pdf`) are obtained by running
the same plotting command at the end of `sixmode.R`, applied to different outputs `res` (RW-within-Gibbs,
GMC(RW)-within-Gibbs and GMC(X_2)-within-Gibbs), as described in the comment above that command.

**Example 5 (logistic regression).** The different Markov chain samplers store their output differently: for some
of them the **rows** of the output matrix are the iterations of the Markov chain (`rw_mc`, `ind_mc`, `mixture_mh`
and the package function `geomc`), and for the others the **columns** are the Markov chain realizations
(`geom_mc`, `ggeom_mc`, `mala_mc`, `mmala_mc`, `run_hmc` and the GMC(MMALA) code in `geommala.R` and
`geommala.german.R`). The summary code at the end of `logisticcodes.R` and `germancredit.R` (mESS, ESS, MSJD and
autocorrelations) needs to be run accordingly to obtain the numbers in the tables. The results in the paper are
obtained with the custom samplers in this folder; `logisticcodes.R` also shows several equivalent ways of running the
geometric chains with the package function `geomc`.

**Example 6 (spatial GLMM).** Each sampler script runs one Markov chain and saves its output as
`poissonlog_<sampler>.Rdata`; `summary.R` loads one of these files (change the file name in `load()`) and computes the
reported summaries. `spostmean.txt` contains the estimate of the posterior mean of the latent vector *S* that is used
as the mean of the approximate target density *g*.

**Example 7 (variable selection).** The tables for the different values of *R*² are obtained by setting the value of
`Rsquared` in `iid.R`, `ar.R`, `factor.R`, `compsymm.R` and `extreme.R`. The summary numbers in the tables are
obtained as shown at the bottom of `iid.R`. The original settings (100 replications, *p* = 10,000 covariates,
50,000 iterations for the random walk chains) take a long time to run; for testing, the values of `n.iter1`,
`n.iter2` and `N.rep` (and `ncovar`) can be decreased.

## Data

* **Pima Indian data** (Example 5): `PimaIndiansDiabetes2` from the R package **mlbench**.
* **German Credit data** (Example 5): `example5-logisticregression/german_credit.csv`, the Statlog (German Credit Data)
  data set from the UCI Machine Learning Repository.
* **Rongelap data** (Example 6): `example6-spatialGLMM/Rongelap.RData`, the radionuclide counts on Rongelap Island
  (Diggle, Tawn and Moyeed, 1998), as distributed with the R package **geoRglm**.

## License

The code is released under the GNU General Public License (version 3 or later), the same license as the geommc package.
