# Getting started with blockclusterPDQ

Block clustering, also called co-clustering, partitions the rows and the
columns of a data matrix at the same time, so that the matrix is divided
into homogeneous blocks. `blockclusterPDQ` implements block
probabilistic distance (BPD) clustering and its cluster-size adjusted
version (BPDQ) (Bhat Kapu and Kiruthika 2025), which extend the
probabilistic distance clustering of Ben-Israel and Iyigun (2008) and
Iyigun and Ben-Israel (2008) to two-way data, and a Bayesian version for
Gaussian blocks.

The package has two fitting functions:

- [`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
  clusters the rows and columns with one of six block distances;
- [`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
  adds posterior distributions of the block means and variances.

``` r

library(blockclusterPDQ)
```

## Simulated data

[`rblocknorm()`](https://kskbhat.github.io/blockclusterPDQ/reference/rblocknorm.md)
draws a matrix with Gaussian blocks. Here there are three row clusters
and three column clusters.

``` r

set.seed(2024)
mu <- rbind(c(-0.5, -2.5, 3), c(2.5, 0.5, -3), c(-3.5, 3.5, 0))
sim <- rblocknorm(100, 60, c(0.4, 0.4, 0.2), c(0.3, 0.3, 0.4),
  meanmat = mu, sigmamat = matrix(sqrt(2), 3, 3)
)
sim
#> rblocknorm: 100 x 60 matrix
#> Row cluster counts:     43 38 19 
#> Column cluster counts:  16 18 26
```

## Fitting

``` r

fit <- BPDQ(sim$data, K = 3, L = 3, blockdist = "gaussian")
fit
#> Block PDQ clustering, gaussian distance: 100 x 60 data, K = 3, L = 3
#> Objective 4.32765 after 2 iterations (converged)
#> Row cluster counts:    19 43 38 
#> Column cluster counts: 16 26 18 
#> Block centers:
#>         [,1]    [,2]    [,3]
#> [1,] -3.4211 -0.0505  3.4525
#> [2,] -0.4933  2.9880 -2.5308
#> [3,]  2.4241 -2.8845  0.5704
```

The co-clustering adjusted Rand index (CARI) of Robert et al. (2021)
compares the estimated blocks with the true ones. It equals one when the
block partitions are identical.

``` r

cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem)
#> [1] 1
```

``` r

plot(fit)
```

![](blockclusterPDQ_files/figure-html/unnamed-chunk-5-1.png)

## What the fit contains

The labels are in `row_mem` and `col_mem`, the membership probabilities
in `row_prob` and `col_prob`, the cluster sizes in `row_size` and
`col_size`, and the block parameters, on the scale of the data, in
`params`.

``` r

head(round(fit$row_prob, 3))
#>       [,1]  [,2]  [,3]
#> [1,] 0.832 0.086 0.082
#> [2,] 0.079 0.099 0.821
#> [3,] 0.056 0.862 0.082
#> [4,] 0.066 0.838 0.095
#> [5,] 0.051 0.880 0.069
#> [6,] 0.058 0.861 0.081
round(fit$params$mu, 2)
#>       [,1]  [,2]  [,3]
#> [1,] -3.42 -0.05  3.45
#> [2,] -0.49  2.99 -2.53
#> [3,]  2.42 -2.88  0.57
```

[`summary()`](https://rdrr.io/r/base/summary.html) collects the blocks
in one table.

``` r

summary(fit)
#> Block PDQ clustering, gaussian distance, 100 x 60 data
#> Objective 4.32765 after 2 iterations (converged)
#> 
#> Blocks:
#>  row_cluster col_cluster n_rows n_cols       mu sigma2
#>            1           1     19     16 -3.42111  2.021
#>            2           1     43     16 -0.49326  2.035
#>            3           1     38     16  2.42412  1.860
#>            1           2     19     26 -0.05052  1.970
#>            2           2     43     26  2.98796  1.914
#>            3           2     38     26 -2.88447  1.964
#>            1           3     19     18  3.45251  1.837
#>            2           3     43     18 -2.53084  1.940
#>            3           3     38     18  0.57044  2.028
#> 
#> Mean membership uncertainty: rows 0.158, columns 0.165
```

## Bayesian fit

[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
draws the block means and variances from their posterior distribution
and gives credible intervals; see
[`vignette("bayesian", package = "blockclusterPDQ")`](https://kskbhat.github.io/blockclusterPDQ/articles/bayesian.md).

``` r

bfit <- BBPDQ(sim$data, K = 3, L = 3)
head(summary(bfit)$posterior)
#>     parameter       mean         sd       q2.5      q97.5      ess      rhat
#> 1     mu[1,1]  0.5710089 0.05434481  0.4649964  0.6777194 3320.661 1.0010197
#> 2 sigma2[1,1]  2.0290363 0.11004697  1.8247083  2.2609813 3543.501 1.0010250
#> 3     mu[1,2] -2.8842818 0.04458572 -2.9683208 -2.7953859 3853.856 0.9996152
#> 4 sigma2[1,2]  1.9636020 0.08778963  1.7959668  2.1385779 4000.000 1.0000481
#> 5     mu[1,3]  2.4223348 0.05556124  2.3163278  2.5297791 3782.757 1.0000562
#> 6 sigma2[1,3]  1.8604753 0.10738191  1.6641748  2.0815530 3471.009 1.0003535
```

## Known labels

When the clusters of some rows or columns are known, for example items
that belong to known scales, pass them as `row_labels` or `col_labels`
(`NA` for unknown). They guide the starts and are kept in every
iteration; with `trust` below 1 the data can overrule a label.

``` r

set.seed(2)
lab <- rblocknorm(150, 40, c(0.3, 0.3, 0.4), c(0.5, 0.5),
  meanmat = matrix(c(0, 1, 2, 2, 0, 1), 3)
)
known <- rep(NA, 40)
known[1:8] <- lab$colclass[1:8]
semi <- BPDQ(lab$data, K = 3, L = 2, col_labels = known)
cari(lab$rowclass, lab$colclass, semi$row_mem, semi$col_mem)
#> [1] 0.984244
```

## Ordered categories

For Likert-type answers coded \\1, \ldots, m\\ (or ordered factors), use
the binomial distance.

``` r

set.seed(1)
answers <- rblockbinom(80, 50, c(0.5, 0.5), c(0.4, 0.6),
  probmat = matrix(c(0.2, 0.7, 0.8, 0.4), 2), m = 5
)
bfit2 <- BPDQ(answers$data, K = 2, L = 2, blockdist = "binomial")
cari(answers$rowclass, answers$colclass, bfit2$row_mem, bfit2$col_mem)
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

Iyigun, Cem, and Adi Ben-Israel. 2008. “Probabilistic Distance
Clustering Adjusted for Cluster Size.” *Probability in the Engineering
and Informational Sciences* 22 (4): 603–21.
<https://doi.org/10.1017/S0269964808000351>.

Robert, Valérie, Yann Vasseur, and Vincent Brault. 2021. “Comparing
High-Dimensional Partitions with the Co-Clustering Adjusted Rand Index.”
*Journal of Classification* 38 (1): 158–86.
<https://doi.org/10.1007/s00357-020-09379-w>.
