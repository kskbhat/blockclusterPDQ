# Bayesian block PDQ clustering

``` r

library(blockclusterPDQ)
set.seed(3)
mu <- rbind(c(-0.5, -2.5, 3), c(2.5, 0.5, -3), c(-3.5, 3.5, 0))
sim <- rblocknorm(100, 60, c(0.4, 0.4, 0.2), c(0.3, 0.3, 0.4),
  meanmat = mu, sigmamat = matrix(sqrt(2), 3, 3)
)
```

## The model

[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
first partitions the rows and columns with
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
and the Gaussian distance. It then replaces the likelihood of every
block with the exponential of a loss (a Gibbs posterior, Bissiri et al.
2016). For block \\(k, l)\\ the loss is the Gaussian negative
log-likelihood of its entries, weighted by the memberships, \\
\ell\_{kl}(\mu\_{kl}, \sigma^2\_{kl}) = \sum\_{ij} w^{(kl)}\_{ij}
\left\\\tfrac12\log\sigma^2\_{kl} +
\frac{(x\_{ij}-\mu\_{kl})^2}{2\sigma^2\_{kl}}\right\\, \\ and the
posterior is proportional to the prior times
\\\exp(-\lambda\_{kl}\ell\_{kl})\\. The learning rate \\\lambda\_{kl}\\
is set so that the total weight of the block equals its number of
entries \\N\_{kl}\\. With normal–inverse-gamma priors, \\\sigma^2\_{kl}
\sim \mathrm{Inv\text{-}Gamma}(\alpha, \beta\_{kl})\\ and \\\mu\_{kl}
\mid \sigma^2\_{kl} \sim N(\xi, \sigma^2\_{kl}/\tau)\\, the posterior is
the conjugate posterior of a Gaussian block with \\N\_{kl}\\ entries.

The partition is held at the
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
estimate while the block parameters are drawn (a cut posterior, Plummer
2015). The draws are therefore exact and independent, so no burn-in or
thinning is needed.

## Fitting

``` r

bfit <- BBPDQ(sim$data, K = 3, L = 3)
bfit
#> Bayesian block PDQ clustering, gaussian distance: 100 x 60 data, K = 3, L = 3
#> Objective 4.32304 after 2 iterations (converged)
#> Row cluster counts:    20 46 34 
#> Column cluster counts: 26 15 19 
#> Posterior mean block centers:
#>         [,1]    [,2]    [,3]
#> [1,]  0.0153 -3.5879  3.4517
#> [2,] -3.1252  2.4506  0.4935
#> [3,]  3.0491 -0.4372 -2.5390
#> 4000 posterior draws in 2 chain(s); see summary() for credible intervals
```

## Posterior summaries

[`summary()`](https://rdrr.io/r/base/summary.html) gives, for every
block mean and variance, the posterior mean and standard deviation, the
95% credible interval, the effective sample size and the split R-hat
across chains, on the scale of the data.

``` r

post <- summary(bfit)$posterior
post[, c("parameter", "mean", "q2.5", "q97.5", "ess", "rhat")]
#>      parameter        mean       q2.5      q97.5      ess      rhat
#> 1      mu[1,1]  0.01526776 -0.1004470  0.1255725 3608.294 1.0004315
#> 2  sigma2[1,1]  1.76664769  1.5644050  1.9992643 3720.468 0.9996056
#> 3      mu[1,2] -3.58789072 -3.7522856 -3.4279627 4000.000 1.0003354
#> 4  sigma2[1,2]  2.05821072  1.7529999  2.4140679 3709.819 0.9998616
#> 5      mu[1,3]  3.45166632  3.3006648  3.5975870 3669.922 1.0011111
#> 6  sigma2[1,3]  2.24362605  1.9562772  2.5925131 3934.468 1.0001973
#> 7      mu[2,1] -3.12520873 -3.2065853 -3.0442182 4000.000 0.9995149
#> 8  sigma2[2,1]  2.05191642  1.8963844  2.2236093 3565.337 1.0004121
#> 9      mu[2,2]  2.45061168  2.3449768  2.5565228 3629.623 0.9996016
#> 10 sigma2[2,2]  1.99036226  1.7963945  2.2065383 3794.760 0.9997684
#> 11     mu[2,3]  0.49352011  0.3987929  0.5882366 4000.000 0.9995580
#> 12 sigma2[2,3]  2.03978980  1.8571857  2.2451042 4000.000 0.9995856
#> 13     mu[3,1]  3.04908183  2.9563312  3.1449405 3686.900 0.9995730
#> 14 sigma2[3,1]  2.02004178  1.8427633  2.2239093 3839.163 1.0000700
#> 15     mu[3,2] -0.43722460 -0.5568434 -0.3144834 4000.000 0.9999172
#> 16 sigma2[3,2]  1.90902229  1.6952559  2.1570176 4000.000 0.9995712
#> 17     mu[3,3] -2.53899179 -2.6491953 -2.4237944 3404.942 1.0001667
#> 18 sigma2[3,3]  2.06976547  1.8521210  2.3272049 4000.000 1.0000977
```

The draws themselves are in `bfit$draws`, arrays of dimension draws
\\\times\\ K \\\times\\ L.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) shows the
credible intervals by default, and the posterior draws with
`type = "density"` or `type = "trace"`.

``` r

plot(bfit)
```

![](bayesian_files/figure-html/unnamed-chunk-4-1.png)

``` r

plot(bfit, type = "trace")
```

![](bayesian_files/figure-html/unnamed-chunk-5-1.png)

## Assignment probabilities

For every draw, each row is assigned to the row cluster with the largest
membership probability given the drawn block parameters, and each column
likewise. `row_prob` and `col_prob` hold the proportion of draws in
which each row and column falls in each cluster. Values below one mark
rows and columns whose assignment depends on the uncertainty in the
block parameters. In this example the blocks are well separated and
every row is assigned to the same cluster in all draws:

``` r

summary(apply(bfit$row_prob, 1, max))
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>       1       1       1       1       1       1
```

With more overlap, `plot(bfit, type = "uncertainty")` shows which rows
and columns are uncertain.

## Priors

The defaults are weak: \\\alpha = 2\\, \\\beta\_{kl}\\ equal to the
block variance of the
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
fit (so that the prior mean of each variance is that estimate), \\\tau =
0.05\\ and \\\xi\\ equal to the overall mean. They can be changed
through `prior`, on the scale of the data.

``` r

strong <- BBPDQ(sim$data, K = 3, L = 3, prior = list(mean = 0, tau = 500))
round(strong$params$mu - bfit$params$mu, 2)
#>       [,1]  [,2]  [,3]
#> [1,] -2.22  3.90 -2.03
#> [2,]  5.07 -3.88 -0.71
#> [3,] -3.04  1.93  1.20
```

A strong prior pulls the block means towards `mean`.

## References

Bissiri, Pier Giovanni, Chris C. Holmes, and Stephen G. Walker. 2016. “A
General Framework for Updating Belief Distributions.” *Journal of the
Royal Statistical Society: Series B (Statistical Methodology)* 78 (5):
1103–30. <https://doi.org/10.1111/rssb.12158>.

Plummer, Martyn. 2015. “Cuts in Bayesian Graphical Models.” *Statistics
and Computing* 25 (1): 37–43.
<https://doi.org/10.1007/s11222-014-9503-z>.
