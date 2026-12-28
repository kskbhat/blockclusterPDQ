# Bayesian Block PDQ clustering

Performs Bayesian BPDQ clustering for Gaussian blocks. The rows and the
columns are clustered by
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
with the Gaussian distance and hard memberships, so that Block Cluster
Collapse is avoided. The block means and variances are then drawn from
their Gibbs posterior distribution, which gives credible intervals for
the block parameters and assignment probabilities for the rows and the
columns.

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
  init = c("pdq", "kmeanspp", "kmeans"),
  nstart = 10,
  maxit = 200,
  tol = 0.001,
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

  A numeric data matrix, or an object that can be converted to one. For
  `"binomial"`, the category codes \\1, \ldots, m\\ or factors with
  common levels.

- K, L:

  Numbers of row clusters and column clusters (at least 2).

- size_adjust:

  Logical. If `TRUE` (default) the cluster sizes are estimated. If
  `FALSE` they are kept equal.

- ndraws:

  Number of posterior draws in each chain.

- nchains:

  Number of chains.

- prior:

  A named list of the prior parameters, on the scale of the data:

  `alpha`

  :   Shape \\\alpha\\ of the inverse-gamma prior, greater than 1.
      Default is 2.

  `beta`

  :   Scale \\\beta\_{kl}\\ of the inverse-gamma prior. By default
      \\(\alpha - 1)\\ times the block variance of the BPDQ solution.

  `tau`

  :   Precision parameter \\\tau\\ of the prior of the means. Default is
      0.05.

  `mean`

  :   Prior mean \\\xi\\. By default the overall mean of the data.

- init:

  Method for the starting partitions, applied to the rows and to the
  columns separately: `"pdq"` (default, one-way PDQ clustering),
  `"kmeanspp"` (k-means++ seeding) or `"kmeans"`. With fuzzy memberships
  the partition is first improved by the algorithm with hard
  memberships.

- nstart:

  Number of starts. The start with the largest classification
  log-likelihood (smallest extremal function for `rule = "exp"`) is
  returned.

- maxit:

  Maximum number of iterations.

- tol:

  The iterations stop when the extremal function changes by less than
  `tol`. With hard memberships the partition should also remain the
  same. By default 0.5 for `rule = "pd"` with fuzzy memberships, and
  0.001 otherwise.

- std:

  Logical. If `TRUE` (default) the data are centered and scaled by the
  overall mean and standard deviation of the matrix. The block
  parameters are returned on the original scale. Not used for
  `"binomial"`.

- row_mem, col_mem:

  Optional starting partitions of the rows and the columns, as label
  vectors or membership matrices. Both should be given together, and the
  algorithm is then run once from them.

- row_labels, col_labels:

  Optional known clusters of the rows and the columns: whole numbers or
  a factor, with `NA` for unknown. See *Known clusters*.

- trust:

  A number between 0 and 1, the reliability of the known clusters.
  Default is 1.

- verbose:

  Logical. If `TRUE` the progress of each start is reported.

## Value

An object of class `c("BBPDQ", "BPDQ")`. It has the components of
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md),
where `params` has the posterior means and `row_prob` and `col_prob`
have the assignment probabilities, and in addition:

- draws:

  A list with the arrays `mu` and `sigma2` (draws \\\times K \times L\\)
  and the vector `chain`.

- posterior:

  A data frame with the posterior mean, standard deviation, 95\\ block
  mean and variance.

- prior:

  The prior parameters used.

## Gibbs posterior

For given \\M(x\_{ij})\\, the part of the extremal function of
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
that depends on the parameters of block \\(k, l)\\ is
\$\$\ell\_{kl}(\mu\_{kl}, \sigma^2\_{kl}) = \sum\_{i,j} w\_{ij}^{(kl)}
\left\\\frac{1}{2} \ln \sigma^2\_{kl} + \frac{(x\_{ij} - \mu\_{kl})^2}{2
\sigma^2\_{kl}}\right\\, \qquad w\_{ij}^{(kl)} =
\frac{p\_{k\cdot}(x\_{i\cdot})^2\\ p\_{\cdot l}(x\_{\cdot
j})^2}{q\_{k\cdot}\\ q\_{\cdot l}}.\$\$ It is taken as the loss
function, and the Gibbs posterior is proportional to the prior times
\\\exp(-\sum\_{k,l} \lambda\_{kl} \ell\_{kl})\\. The learning rate
\\\lambda\_{kl}\\ is chosen such that the total weight of the block is
equal to its number of entries \\N\_{kl}\\. With the priors
\\\sigma^2\_{kl} \sim \mathrm{IG}(\alpha, \beta\_{kl})\\ and \\\mu\_{kl}
\mid \sigma^2\_{kl} \sim N(\xi, \sigma^2\_{kl} / \tau)\\, the posterior
is \$\$\sigma^2\_{kl} \mid X \sim \mathrm{IG}(\alpha + N\_{kl}/2,\\
\tilde\beta\_{kl}), \qquad \mu\_{kl} \mid \sigma^2\_{kl}, X \sim
N\left(\tilde\mu\_{kl},\\ \frac{\sigma^2\_{kl}}{\tau +
N\_{kl}}\right),\$\$ where \\\tilde\mu\_{kl} = (\tau \xi + N\_{kl} \bar
x\_{kl}) / (\tau + N\_{kl})\\ and \\\tilde\beta\_{kl} = \beta\_{kl} +
\\\tau \xi^2 + \sum x\_{ij}^2 - (\tau + N\_{kl}) \tilde\mu\_{kl}^2\\ /
2\\. The row and column clusters are kept at the BPDQ solution while the
parameters are drawn. The draws are therefore exact and independent, and
no burn-in is needed.

## Assignment probabilities

For a posterior draw of the block parameters, every row is assigned to
the row cluster with the largest membership probability, given the
column clusters, and every column is assigned in the same way. The
proportions of the draws are returned in `row_prob` and `col_prob`. At
most 1000 draws, equally spaced over all the draws, are used for this
purpose.

## References

Bhat Kapu, S. and Kiruthika, C. (2025). Block Probabilistic Distance
Clustering: A Unified Framework and Evaluation. Research Square,
preprint.
[doi:10.21203/rs.3.rs-6973596/v1](https://doi.org/10.21203/rs.3.rs-6973596/v1)

## See also

[`summary.BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/summary.BBPDQ.md)
and
[`plot.BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/plot.BBPDQ.md)
for the posterior summaries and plots,
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
for BPDQ clustering without a prior.

## Examples

``` r
set.seed(1)
sim <- rblocknorm(60, 40, c(0.4, 0.6), c(0.3, 0.3, 0.4),
  meanmat = matrix(c(0, 3, -3, 0, 3, -3), nrow = 2)
)
bfit <- BBPDQ(sim$data, K = 2, L = 3, ndraws = 500)
bfit
#> Bayesian Block PDQ (BPDQ) clustering, gaussian distance, hard memberships
#> Data: 60 rows, 40 columns; K = 2, L = 3
#> Extremal function: 0.888063 after 2 iterations (converged)
#> Rows in each row cluster:        35 25 
#> Columns in each column cluster:  15 16 9 
#> Block means (posterior mean):
#>          col 1  col 2    col 3
#> row 1  2.96416 -2.986  0.08654
#> row 2 -0.05574  2.913 -2.96072
#> 1000 posterior draws in 2 chain(s); summary() gives the credible intervals
summary(bfit)$posterior
#>      parameter        mean         sd        q2.5       q97.5       ess
#> 1      mu[1,1]  2.96415558 0.04255833  2.87842107  3.04439098  842.2649
#> 2  sigma2[1,1]  1.07695830 0.06655900  0.96304992  1.22344315  484.9337
#> 3      mu[1,2] -2.98633583 0.04458395 -3.06953714 -2.89971521  941.3354
#> 4  sigma2[1,2]  1.12427046 0.06735779  1.00575276  1.26474773  907.8664
#> 5      mu[1,3]  0.08654476 0.05673011 -0.02112482  0.20002976  894.5127
#> 6  sigma2[1,3]  1.07410507 0.08644686  0.91336650  1.25021654  986.0921
#> 7      mu[2,1] -0.05573518 0.05561978 -0.16232426  0.05092683 1000.0000
#> 8  sigma2[2,1]  1.11558323 0.08128082  0.96421112  1.27696618 1000.0000
#> 9      mu[2,2]  2.91316081 0.04901380  2.82106950  3.00911950  983.2264
#> 10 sigma2[2,2]  1.00521014 0.06996098  0.88239859  1.15759075  871.5075
#> 11     mu[2,3] -2.96071520 0.06687769 -3.08459220 -2.82404674  921.8006
#> 12 sigma2[2,3]  0.99439298 0.09144465  0.84114761  1.18930265 1000.0000
#>         rhat
#> 1  0.9980772
#> 2  1.0017991
#> 3  0.9982243
#> 4  0.9999442
#> 5  0.9984236
#> 6  0.9996356
#> 7  0.9988676
#> 8  0.9998097
#> 9  1.0009000
#> 10 1.0001199
#> 11 0.9982691
#> 12 0.9984634
```
