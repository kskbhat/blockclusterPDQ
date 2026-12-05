
<!-- README.md is generated from README.Rmd. Please edit that file. -->

# blockclusterPDQ <img src="man/figures/logo.png" align="right" height="139" alt="blockclusterPDQ logo" />

<!-- badges: start -->

[![R-CMD-check](https://github.com/kskbhat/blockclusterpdq/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/kskbhat/blockclusterpdq/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

`blockclusterPDQ` clusters the rows and the columns of a data matrix at
the same time. It implements block probabilistic distance (BPD)
clustering and its cluster-size adjusted version (BPDQ), with squared
Euclidean, Euclidean, Mahalanobis, Gaussian, Student-t and chi-square
block distances, and a Bayesian version (BBPDQ) for Gaussian blocks
based on a calibrated Gibbs posterior.

The main features are:

- a classification step with multi-start selection that avoids the block
  cluster collapse of the fuzzy algorithm;
- initialization and stopping rules in the style of the `blockcluster`
  package (`bpdq_strategy()`);
- a Gibbs posterior with an information-matched learning rate and a cut
  posterior that gives exact independent draws (`bayes_control()`);
- posterior summaries, credible intervals, effective sample sizes and
  split R-hat for every block parameter;
- the co-clustering adjusted Rand index (`cari()`) and data generators
  for Gaussian and Poisson block data (`rblocknorm()`, `rblockpois()`).

## Installation

Install the development version from GitHub with:

``` r
# install.packages("remotes")
remotes::install_github("kskbhat/blockclusterpdq")
```

## Example

``` r
library(blockclusterPDQ)
set.seed(1)
sim <- rblocknorm(100, 60, c(0.4, 0.6), c(0.3, 0.3, 0.4),
  meanmat = matrix(c(0, 3, -3, 0, 3, -3), nrow = 2)
)

# Block PD clustering with the Gaussian probabilistic distance
fit <- BPDQ(sim$data, K = 2, L = 3, pdtype = "pd", blockdist = "gaussianpd")
fit
#> Block PD clustering (PDBQ, gaussianpd distance, classify): 100 x 60 data, K = 2, L = 3
#> Objective = 3000   JDF = 867.166   iterations = 4   converged = TRUE
#> Row cluster counts:     57 43 
#> Column cluster counts:  12 22 26 
#> Block centers (data scale):
#>         [,1]    [,2]    [,3]
#> [1,]  2.9818 -2.9739  0.0110
#> [2,] -0.0644  3.0001 -3.0348
cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem)
#> [1] 1
```

``` r
plot(fit, type = "blockcluster")
```

<img src="man/figures/README-plot-1.png" width="100%" />

The Bayesian version returns posterior summaries of the block means and
variances:

``` r
bfit <- BPDQ(sim$data, K = 2, L = 3, method = "BBPDQ",
  bayes = bayes_control(n_iter = 1000, burnin = 200, nchains = 2)
)
head(summary(bfit)$posterior)
#>     parameter        mean         sd        q2.5       q97.5      ess      rhat
#> 1     mu[1,1]  2.98390315 0.04014909  2.90324862  3.06284564 1490.097 0.9993024
#> 2 sigma2[1,1]  1.02166884 0.05536596  0.91603207  1.13270939 1582.553 0.9997330
#> 3     mu[1,2] -2.97355994 0.02756450 -3.02825197 -2.92180204 1498.139 1.0003216
#> 4 sigma2[1,2]  0.98333378 0.03935965  0.90962412  1.06791082 1467.059 1.0000616
#> 5     mu[1,3]  0.01039553 0.02694546 -0.04017584  0.06445344 1462.381 0.9992901
#> 6 sigma2[1,3]  1.06662933 0.03923326  0.99121325  1.14487272 1556.311 0.9994654
```

## Learn more

See `vignette("intro", package = "blockclusterPDQ")` and the reference
pages on the [package
website](https://kskbhat.github.io/blockclusterpdq/).
