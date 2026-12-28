# Bayesian BPDQ clustering

``` r

library(blockclusterPDQ)
```

BPDQ clustering (Bhat Kapu and Kiruthika 2025) gives point estimates of
the block parameters. Bayesian BPDQ clustering also gives their
posterior distribution, from which credible intervals and assignment
probabilities are obtained. It is available for Gaussian blocks in the
function
[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md).

## Model

For given \\M(x\_{ij})\\, the part of the extremal function that depends
on the parameters of block \\(k, l)\\ is

\\ \ell\_{kl}(\mu\_{kl}, \sigma^2\_{kl}) = \sum\_{i,j} w^{(kl)}\_{ij}
\left\\\frac{1}{2}\ln\sigma^2\_{kl} +
\frac{(x\_{ij}-\mu\_{kl})^2}{2\sigma^2\_{kl}}\right\\, \qquad
w^{(kl)}\_{ij} = \frac{p\_{k\cdot}(\mathbf{x}\_{i\cdot})^2\\ p\_{\cdot
l}(\mathbf{x}\_{\cdot j})^2}{q\_{k\cdot}\\ q\_{\cdot l}}. \\

This is the loss function of the Gibbs posterior, which is proportional
to the prior times \\\exp(-\sum\_{k,l} \lambda\_{kl} \ell\_{kl})\\. The
learning rate \\\lambda\_{kl}\\ is chosen such that the total weight of
a block is equal to its number of entries \\N\_{kl}\\. The priors are

\\ \sigma^2\_{kl} \sim \mathrm{IG}(\alpha, \beta\_{kl}), \qquad
\mu\_{kl} \mid \sigma^2\_{kl} \sim N(\xi, \sigma^2\_{kl}/\tau), \\

and the posterior is of the same form. The row and column clusters are
first obtained by
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
with hard memberships and are kept fixed when the parameters are drawn.
Hence the draws are independent and no burn-in is needed.

## Example

``` r

set.seed(3)
mu <- rbind(c(-0.5, -2.5, 3), c(2.5, 0.5, -3), c(-3.5, 3.5, 0))
sim <- rblocknorm(100, 60, c(0.4, 0.4, 0.2), c(0.3, 0.3, 0.4),
  meanmat = mu, sigmamat = 1.5
)
bfit <- BBPDQ(sim$data, K = 3, L = 3)
bfit
#> Bayesian Block PDQ (BPDQ) clustering, gaussian distance, hard memberships
#> Data: 100 rows, 60 columns; K = 3, L = 3
#> Extremal function: 3.16396 after 2 iterations (converged)
#> Rows in each row cluster:        34 46 20 
#> Columns in each column cluster:  26 19 15 
#> Block means (posterior mean):
#>          col 1   col 2   col 3
#> row 1  3.05193 -2.5415 -0.4335
#> row 2 -3.13099  0.4927  2.4454
#> row 3  0.01765  3.4481 -3.5926
#> 4000 posterior draws in 2 chain(s); summary() gives the credible intervals
```

[`summary()`](https://rdrr.io/r/base/summary.html) gives the posterior
mean, the standard deviation, the 95% credible interval, the effective
sample size and the split R-hat of every block mean and variance.

``` r

post <- summary(bfit)$posterior
print(post, digits = 3)
#>      parameter    mean     sd   q2.5  q97.5  ess rhat
#> 1      mu[1,1]  3.0519 0.0511  2.953  3.152 3509    1
#> 2  sigma2[1,1]  2.2691 0.1088  2.066  2.494 3677    1
#> 3      mu[1,2] -2.5415 0.0610 -2.663 -2.420 4000    1
#> 4  sigma2[1,2]  2.3289 0.1327  2.086  2.599 3736    1
#> 5      mu[1,3] -0.4335 0.0652 -0.563 -0.308 3855    1
#> 6  sigma2[1,3]  2.1464 0.1348  1.906  2.432 3701    1
#> 7      mu[2,1] -3.1310 0.0438 -3.219 -3.045 3995    1
#> 8  sigma2[2,1]  2.3083 0.0949  2.133  2.504 3558    1
#> 9      mu[2,2]  0.4927 0.0519  0.392  0.592 3964    1
#> 10 sigma2[2,2]  2.2963 0.1072  2.096  2.514 3796    1
#> 11     mu[2,3]  2.4454 0.0575  2.334  2.558 3813    1
#> 12 sigma2[2,3]  2.2373 0.1222  2.013  2.492 4000    1
#> 13     mu[3,1]  0.0177 0.0624 -0.105  0.142 3876    1
#> 14 sigma2[3,1]  1.9909 0.1242  1.767  2.256 3868    1
#> 15     mu[3,2]  3.4481 0.0822  3.286  3.609 3805    1
#> 16 sigma2[3,2]  2.5261 0.1820  2.203  2.913 4000    1
#> 17     mu[3,3] -3.5926 0.0856 -3.762 -3.421 3623    1
#> 18 sigma2[3,3]  2.3164 0.1939  1.970  2.752 3998    1
```

The default plot shows the posterior means and the credible intervals.

``` r

plot(bfit)
```

![](bayesian_files/figure-html/unnamed-chunk-4-1.png)

The posterior draws are in `bfit$draws`, and they can be plotted with
`type = "density"` or `type = "trace"`.

``` r

plot(bfit, type = "trace")
```

![](bayesian_files/figure-html/unnamed-chunk-5-1.png)

## Assignment probabilities

For a posterior draw of the block parameters, every row is assigned to
the most probable row cluster and every column to the most probable
column cluster. The proportions of the draws are in `row_prob` and
`col_prob`. If the largest probability of a row is less than one, its
assignment depends on the uncertainty of the block parameters.

``` r

summary(apply(bfit$row_prob, 1, max))
#>    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
#>       1       1       1       1       1       1
```

## Prior parameters

By default \\\alpha = 2\\, \\\beta\_{kl}\\ is the block variance of the
BPDQ solution multiplied by \\\alpha - 1\\, \\\tau = 0.05\\ and \\\xi\\
is the overall mean of the data. This is a weak prior. The parameters
can be changed by the argument `prior`, on the scale of the data. A
large `tau` moves the block means towards the prior mean.

``` r

strong <- BBPDQ(sim$data, K = 3, L = 3, prior = list(mean = 0, tau = 500))
round(bfit$params$mu, 2)
#>       [,1]  [,2]  [,3]
#> [1,]  3.05 -2.54 -0.43
#> [2,] -3.13  0.49  2.45
#> [3,]  0.02  3.45 -3.59
round(strong$params$mu, 2)
#>       [,1]  [,2]  [,3]
#> [1,]  1.49  0.01 -1.35
#> [2,] -1.43  1.95 -0.22
#> [3,]  0.31 -2.21  1.42
```

## References

Bhat Kapu, Shrikrishna, and C Kiruthika. 2025. *Block Probabilistic
Distance Clustering: A Unified Framework and Evaluation*.
<https://doi.org/10.21203/rs.3.rs-6973596/v1>.
