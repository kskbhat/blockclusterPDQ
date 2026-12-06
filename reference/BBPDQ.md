# Bayesian block probabilistic distance clustering

Bayesian version of
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
for Gaussian blocks. The rows and columns are first partitioned by
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
with the Gaussian distance; the block means and variances are then drawn
from a calibrated Gibbs posterior, and the uncertainty of the block
parameters is carried to the row and column assignments.

## Usage

``` r
BBPDQ(
  X,
  K,
  L,
  size_adjust = TRUE,
  ndraws = 2000,
  nchains = 2,
  prior = list(),
  init = c("kmeanspp", "kmeans"),
  nstart = 10,
  maxit = 200,
  tol = 1e-06,
  std = TRUE,
  row_mem = NULL,
  col_mem = NULL,
  row_labels = NULL,
  col_labels = NULL,
  trust = 1,
  verbose = FALSE
)
```

## Arguments

- X:

  Numeric data matrix, or an object coercible with
  [`as.matrix()`](https://rdrr.io/r/base/matrix.html).

- K:

  Number of row clusters (at least 2).

- L:

  Number of column clusters (at least 2).

- size_adjust:

  Logical. `TRUE` (default) estimates the row and column cluster sizes
  (BPDQ); `FALSE` keeps them equal (BPD).

- ndraws:

  Number of posterior draws per chain.

- nchains:

  Number of chains. With two or more, the summary reports the split
  R-hat across chains.

- prior:

  Named list of prior settings, on the scale of the data:

  `alpha`

  :   Inverse-gamma shape (default 2; must exceed 1).

  `beta`

  :   Inverse-gamma scale; by default \\(\alpha-1)\\ times the block
      variance of the BPDQ fit, so the prior mean of each variance is
      that estimate.

  `tau`

  :   Prior precision multiplier of the means (default 0.05, a weak
      prior).

  `mean`

  :   Prior mean \\\xi\\ of the block means (default: the overall mean
      of the data).

- init:

  Starting partitions: `"kmeanspp"` (default; k-means++ seeding of the
  rows and of the columns) or `"kmeans"` (k-means on the rows and on the
  columns). Ignored when `row_mem` and `col_mem` are given.

- nstart:

  Number of starts.

- maxit:

  Maximum number of iterations of each start.

- tol:

  Relative tolerance on the change of the block centers.

- std:

  Logical. If `TRUE` (default), continuous data are centered and scaled
  by the overall mean and standard deviation of the matrix before
  fitting; the block parameters are reported on the original scale. One
  global transformation keeps the block structure intact. Not used with
  `"binomial"`.

- row_mem, col_mem:

  Optional starting row and column partitions, as label vectors or as
  membership matrices (one row per object). Both must be given together;
  a single start is then run from them.

- row_labels, col_labels:

  Optional known row and column clusters for semi-supervised clustering:
  whole numbers from 1 to `K` (or `L`), or a factor, with `NA` for
  unknown. See *Semi-supervised clustering*.

- trust:

  Reliability of the known labels, between 0 and 1. `1` (default) fixes
  them; smaller values let the data overrule them.

- verbose:

  Logical; report the progress of each start.

## Value

An object of class `c("BBPDQ", "BPDQ")`: the components of
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md),
with `params` holding posterior means, `row_prob` and `col_prob` holding
assignment probabilities, and in addition

- draws:

  List with arrays `mu` and `sigma2` of dimension (draws x K x L) on the
  data scale, and the vector `chain`.

- posterior:

  Data frame with the posterior mean, standard deviation, 95\\ mean and
  variance.

- prior:

  The prior settings used, on the data scale.

## Details

The Gibbs posterior (Bissiri, Holmes and Walker, 2016) of block \\(k,
l)\\ is proportional to the prior times
\\\exp(-\lambda\_{kl}\ell\_{kl})\\, where \\\ell\_{kl}\\ is the Gaussian
negative log-likelihood of the block entries weighted by the BPDQ
memberships. The learning rate \\\lambda\_{kl}\\ is set so that the
total weight of the block equals its number of entries \\N\_{kl}\\; the
posterior is then the normal-inverse-gamma posterior of a Gaussian block
given the partition: \$\$\sigma^2\_{kl} \mid X \sim
\mathrm{Inv\text{-}Gamma}(\alpha + N\_{kl}/2,\\ \tilde\beta\_{kl}),
\qquad \mu\_{kl} \mid \sigma^2\_{kl}, X \sim N(\tilde\mu\_{kl},\\
\sigma^2\_{kl}/(\tau + N\_{kl})),\$\$ with \\\tilde\mu\_{kl} =
(\tau\xi + N\_{kl}\bar x\_{kl})/(\tau + N\_{kl})\\ and
\\\tilde\beta\_{kl} = \beta\_{kl} + \\\tau\xi^2 + \sum x^2 - (\tau +
N\_{kl})\tilde\mu\_{kl}^2\\/2\\. The partition is held at the BPDQ
estimate while the parameters are drawn, as in a cut posterior (Plummer,
2015), so the draws are exact and independent: no burn-in or thinning is
needed.

For every draw, each row is assigned to the row cluster with the largest
membership probability given the drawn parameters and the estimated
column partition, and each column likewise given the estimated row
partition. The proportions of draws give the assignment probabilities
`row_prob` and `col_prob`. Known labels (`row_labels`, `col_labels`) are
used in the point estimate and in every posterior assignment draw, as in
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md).

## References

Bissiri, P. G., Holmes, C. C. and Walker, S. G. (2016). A general
framework for updating belief distributions. *Journal of the Royal
Statistical Society: Series B*, 78(5), 1103–1130.

Plummer, M. (2015). Cuts in Bayesian graphical models. *Statistics and
Computing*, 25(1), 37–43.

## See also

[`summary.BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/summary.BBPDQ.md)
and
[`plot.BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/plot.BBPDQ.md)
for posterior summaries and plots;
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
for the point estimate.

## Examples

``` r
set.seed(1)
sim <- rblocknorm(60, 40, c(0.4, 0.6), c(0.3, 0.3, 0.4),
  meanmat = matrix(c(0, 3, -3, 0, 3, -3), nrow = 2)
)
bfit <- BBPDQ(sim$data, K = 2, L = 3, ndraws = 500)
bfit
#> Bayesian block PDQ clustering, gaussian distance: 60 x 40 data, K = 2, L = 3
#> Objective 2.93488 after 3 iterations (converged)
#> Row cluster counts:    35 25 
#> Column cluster counts: 16 15 9 
#> Posterior mean block centers:
#>         [,1]    [,2]    [,3]
#> [1,] -2.9854  2.9632  0.0865
#> [2,]  2.9112 -0.0537 -2.9607
#> 1000 posterior draws in 2 chain(s); see summary() for credible intervals
head(summary(bfit)$posterior)
#>     parameter        mean         sd        q2.5      q97.5      ess      rhat
#> 1     mu[1,1] -2.98540593 0.04207569 -3.07019816 -2.9060604 842.3402 0.9980768
#> 2 sigma2[1,1]  1.12274106 0.06715896  1.00752997  1.2702823 484.7934 1.0017884
#> 3     mu[1,2]  2.96321675 0.04509996  2.87902559  3.0508386 941.2209 0.9982247
#> 4 sigma2[1,2]  1.07847371 0.06674177  0.96129892  1.2179282 907.7299 0.9999455
#> 5     mu[1,3]  0.08654476 0.05673011 -0.02112482  0.2000298 894.5127 0.9984236
#> 6 sigma2[1,3]  1.07410507 0.08644686  0.91336650  1.2502165 986.0921 0.9996356
```
