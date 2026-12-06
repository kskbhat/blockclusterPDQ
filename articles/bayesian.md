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
#> [1,]  0.0152 -3.5878  3.4516
#> [2,] -3.1252  2.4507  0.4935
#> [3,]  3.0491 -0.4373 -2.5390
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
#> 1      mu[1,1]  0.01522072 -0.1001079  0.1260073 3955.287 1.0004249
#> 2  sigma2[1,1]  1.76671931  1.5644919  1.9992643 3710.943 0.9995933
#> 3      mu[1,2] -3.58777665 -3.7541841 -3.4251679 4000.000 1.0002766
#> 4  sigma2[1,2]  2.05803391  1.7529999  2.4138311 3709.195 0.9999072
#> 5      mu[1,3]  3.45160293  3.2984108  3.5987302 3381.650 1.0012469
#> 6  sigma2[1,3]  2.24363114  1.9573663  2.5925131 3925.911 1.0000587
#> 7      mu[2,1] -3.12521776 -3.2064683 -3.0447121 4000.000 0.9995178
#> 8  sigma2[2,1]  2.05178473  1.8963844  2.2236093 3561.104 1.0004286
#> 9      mu[2,2]  2.45065681  2.3452934  2.5564894 3622.992 0.9995917
#> 10 sigma2[2,2]  1.99033267  1.7963945  2.2065383 3787.742 0.9997602
#> 11     mu[2,3]  0.49350203  0.3997720  0.5881684 4000.000 0.9995543
#> 12 sigma2[2,3]  2.03987444  1.8571857  2.2451042 4000.000 0.9995797
#> 13     mu[3,1]  3.04912018  2.9564761  3.1445568 3701.215 0.9995865
#> 14 sigma2[3,1]  2.02017188  1.8427633  2.2239317 3843.920 1.0000725
#> 15     mu[3,2] -0.43726986 -0.5578203 -0.3157534 4000.000 0.9999246
#> 16 sigma2[3,2]  1.90901114  1.6944656  2.1570176 4000.000 0.9995497
#> 17     mu[3,3] -2.53898443 -2.6494326 -2.4260838 3402.633 1.0001616
#> 18 sigma2[3,3]  2.06979424  1.8521210  2.3272049 4000.000 0.9999959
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
#> [1,] -0.01  2.24 -1.96
#> [2,]  0.92 -1.03 -0.18
#> [3,] -1.10  0.22  1.11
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
