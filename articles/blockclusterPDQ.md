# Getting started with blockclusterPDQ

Block clustering, also called co-clustering, partitions the rows and the
columns of a data matrix at the same time, so that the matrix is divided
into homogeneous blocks. `blockclusterPDQ` implements block
probabilistic distance (BPD) clustering and its cluster-size adjusted
version (BPDQ) (Bhat Kapu and Kiruthika 2025), which extend the
probabilistic distance clustering of Ben-Israel and Iyigun (2008) and
Iyigun and Ben-Israel (2008) to two-way data, together with a Bayesian
version for Gaussian blocks.

``` r

library(blockclusterPDQ)
```

## Simulated Gaussian blocks

[`rblocknorm()`](https://kskbhat.github.io/blockclusterPDQ/reference/rblocknorm.md)
draws a matrix from a Gaussian latent block model. Here there are three
row clusters and three column clusters.

``` r

set.seed(2024)
u <- 3
mu <- rbind(c(-0.5, -u + 0.5, u), c(u - 0.5, 0.5, -u), c(-u - 0.5, u + 0.5, 0))
sim <- rblocknorm(100, 60, c(0.4, 0.4, 0.2), c(0.3, 0.3, 0.4),
  meanmat = mu, sigmamat = matrix(sqrt(2), 3, 3)
)
sim
#> rblocknorm: 100 x 60 matrix
#> Row cluster counts:     43 38 19 
#> Column cluster counts:  16 18 26
```

## Fitting block PDQ clustering

[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
runs a multi-start strategy: several short runs from random starts, then
a long run from the best one (see
[`bpdq_strategy()`](https://kskbhat.github.io/blockclusterPDQ/reference/bpdq_strategy.md)
and
[`vignette("strategies", package = "blockclusterPDQ")`](https://kskbhat.github.io/blockclusterPDQ/articles/strategies.md)).

``` r

fit <- BPDQ(sim$data, K = 3, L = 3, blockdist = "gaussianpd",
  strategy = bpdq_strategy(nbtry = 1, nbxem = 3)
)
fit
#> Block PDQ clustering (PDBQ, gaussianpd distance, classify): 100 x 60 data, K = 3, L = 3
#> Objective = 4.32765   JDF = 0.503081   iterations = 4   converged = TRUE
#> Row cluster counts:     19 43 38 
#> Column cluster counts:  16 26 18 
#> Block centers (data scale):
#>         [,1]    [,2]    [,3]
#> [1,] -3.4211 -0.0505  3.4525
#> [2,] -0.4933  2.9880 -2.5308
#> [3,]  2.4241 -2.8845  0.5704
```

The co-clustering adjusted Rand index (CARI) of Robert et al. (2021)
compares the estimated blocks with the true ones; it equals one for
identical block partitions.

``` r

cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem)
#> [1] 1
```

``` r

plot(fit, type = "blockcluster")
```

![](blockclusterPDQ_files/figure-html/unnamed-chunk-5-1.png)

The fitted object holds the hard labels (`row_mem`, `col_mem`), the PD
membership probabilities (`row_mem_prob`, `col_mem_prob`), the cluster
sizes and the block parameters on the original data scale.

``` r

head(round(fit$row_mem_prob, 3))
#>       [,1]  [,2]  [,3]
#> [1,] 0.832 0.086 0.082
#> [2,] 0.079 0.099 0.821
#> [3,] 0.056 0.862 0.082
#> [4,] 0.066 0.838 0.095
#> [5,] 0.051 0.880 0.069
#> [6,] 0.058 0.861 0.081
fit$params_original$mu
#>            [,1]        [,2]       [,3]
#> [1,] -3.4211130 -0.05051985  3.4525057
#> [2,] -0.4932623  2.98796338 -2.5308434
#> [3,]  2.4241153 -2.88446984  0.5704386
```

## Bayesian block PDQ

`method = "BBPDQ"` draws the block means and variances from a calibrated
Gibbs posterior (Bissiri et al. 2016). See
[`vignette("bayesian", package = "blockclusterPDQ")`](https://kskbhat.github.io/blockclusterPDQ/articles/bayesian.md)
for the details.

``` r

bfit <- BPDQ(sim$data, K = 3, L = 3, method = "BBPDQ",
  strategy = bpdq_strategy(nbtry = 1, nbxem = 3),
  bayes = bayes_control(n_iter = 1000, burnin = 200, nchains = 2)
)
head(summary(bfit)$posterior)
#>     parameter       mean         sd       q2.5      q97.5      ess      rhat
#> 1     mu[1,1] -2.8835333 0.04428135 -2.9704532 -2.8001954 1429.231 0.9997157
#> 2 sigma2[1,1]  1.9635542 0.08702597  1.8055202  2.1534687 1596.156 0.9994591
#> 3     mu[1,2]  2.4239275 0.05302540  2.3209719  2.5267666 1600.000 0.9993803
#> 4 sigma2[1,2]  1.8597539 0.10673577  1.6549160  2.0748530 1600.000 1.0001914
#> 5     mu[1,3]  0.5714531 0.05553650  0.4554837  0.6829604 1517.824 1.0007398
#> 6 sigma2[1,3]  2.0260280 0.10836055  1.8197497  2.2391391 1539.835 1.0013645
```

## Count data

For contingency tables, the chi-square block distance is used with
[`rblockpois()`](https://kskbhat.github.io/blockclusterPDQ/reference/rblockpois.md)
data.

``` r

set.seed(1)
counts <- rblockpois(80, 50, c(0.5, 0.5), c(0.4, 0.6), matrix(c(1, 6, 5, 2), 2))
cfit <- BPDQ(counts$data, K = 2, L = 2, blockdist = "chisquare",
  strategy = bpdq_strategy(nbtry = 1, nbxem = 3)
)
cari(counts$rowclass, counts$colclass, cfit$row_mem, cfit$col_mem)
#> [1] 1
```

## References

Ben-Israel, Adi, and Cem Iyigun. 2008. “Probabilistic d-Clustering.”
*Journal of Classification* 25: 5–26.
<https://doi.org/10.1007/s00357-008-9002-z>.

Bhat Kapu, Shrikrishna, and C. Kiruthika. 2025. “Block Probabilistic
Distance Clustering: A Unified Framework and Evaluation.” *Research
Square (Preprint)*, ahead of print.
<https://doi.org/10.21203/rs.3.rs-6973596/v1>.

Bissiri, Pier Giovanni, Chris C. Holmes, and Stephen G. Walker. 2016. “A
General Framework for Updating Belief Distributions.” *Journal of the
Royal Statistical Society: Series B (Statistical Methodology)* 78 (5):
1103–30. <https://doi.org/10.1111/rssb.12158>.

Iyigun, Cem, and Adi Ben-Israel. 2008. “Probabilistic Distance
Clustering Adjusted for Cluster Size.” *Probability in the Engineering
and Informational Sciences* 22 (4): 603–21.
<https://doi.org/10.1017/S0269964808000351>.

Robert, Valérie, Yann Vasseur, and Vincent Brault. 2021. “Comparing
High-Dimensional Partitions with the Co-Clustering Adjusted Rand Index.”
*Journal of Classification* 38 (1): 158–86.
<https://doi.org/10.1007/s00357-020-09379-w>.
