# Block distances and fitting options

``` r

library(blockclusterPDQ)
```

## The algorithm

Each block \\(k, l)\\ has a center \\\mu\_{kl}\\ (and, for some
distances, a scale) and a distance \\d\_{kl}(x)\\ from an entry \\x\\.
The distance of row \\i\\ from row cluster \\k\\ adds the distances of
its entries to the blocks of that row cluster, \\d\_{ik} = \sum_l
q_l^{-1} \sum\_{j \in l} d\_{kl}(x\_{ij})\\, and the probability that
row \\i\\ belongs to row cluster \\k\\ is proportional to \\q_k /
d\_{ik}\\, where \\q_k\\ is the size of the cluster. Columns are treated
in the same way.
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
alternates a row step, a column step and a step that updates the block
parameters, assigning every row and column to its most probable cluster,
until the partition no longer changes. The membership probabilities are
returned at the end.

## Choosing a distance

| `blockdist` | \\d\_{kl}(x)\\ | Use for |
|----|----|----|
| `"sqeuclidean"` | \\(x-\mu)^2\\ | continuous data, equal block variances |
| `"euclidean"` | \\\lvert x-\mu\rvert\\ (center = block median) | continuous data with some outliers |
| `"mahalanobis"` | \\\lvert x-\mu\rvert/\sigma\\ | blocks with different spreads |
| `"gaussian"` | \\(x-\mu)^2/(2\sigma^2)\\ (Tortora et al. 2020) | Gaussian blocks with different variances |
| `"t"` | \\\tfrac{\nu+1}{2}\log\\1+(x-\mu)^2/(\nu\sigma^2)\\\\ (Tortora et al. 2020) | heavy-tailed data |
| `"chisquare"` | \\\lvert x-\mu\rvert/\sqrt{\mu}\\ | non-negative counts |

In the next example, column clusters 1 and 3 have the same block means
and differ only in their variances. Only the Gaussian distance, which
estimates a variance for every block, can separate them. The other
distances leave one column cluster empty (with a warning, suppressed
here) or split the columns arbitrarily.

``` r

set.seed(11)
mu <- rbind(c(0, 2, 0), c(2, 0, 2))
sdev <- rbind(c(0.5, 3, 1), c(3, 0.5, 1))
sim <- rblocknorm(100, 60, c(0.5, 0.5), c(0.3, 0.3, 0.4), meanmat = mu, sigmamat = sdev)
dists <- c("sqeuclidean", "euclidean", "mahalanobis", "gaussian")
sapply(dists, function(b) {
  set.seed(1)
  f <- suppressWarnings(BPDQ(sim$data, K = 2, L = 3, blockdist = b))
  cari(sim$rowclass, sim$colclass, f$row_mem, f$col_mem)
})
#> sqeuclidean   euclidean mahalanobis    gaussian 
#>   0.7498479   0.7498479   0.7498479   1.0000000
```

With heavy tails, the Student-t distance keeps outlying entries from
pulling the blocks apart, and estimates the degrees of freedom of every
block.

``` r

set.seed(5)
z <- sample(1:2, 100, TRUE)
w <- sample(1:3, 60, TRUE)
X <- rbind(c(0, 3, -3), c(3, 0, -3))[z, w] + matrix(rt(100 * 60, df = 2), 100)
set.seed(1)
ft <- BPDQ(X, K = 2, L = 3, blockdist = "t")
fg <- BPDQ(X, K = 2, L = 3, blockdist = "gaussian")
c(t = cari(z, w, ft$row_mem, ft$col_mem), gaussian = cari(z, w, fg$row_mem, fg$col_mem))
#>         t  gaussian 
#> 1.0000000 0.2533293
round(ft$params$df, 1)
#>      [,1] [,2] [,3]
#> [1,]  1.8  2.4  2.2
#> [2,]  2.0  2.2  2.1
```

## Cluster sizes

`size_adjust = TRUE` (the default, BPDQ) estimates the cluster sizes
\\q_k \propto \sqrt{\sum\_{i \in k} d\_{ik}}\\; `size_adjust = FALSE`
(BPD) keeps them equal. When the blocks overlap heavily, the size update
favors large clusters and can absorb the small ones, so BPD is the safer
choice there. In this example BPDQ empties a row cluster and warns about
it; BPD recovers the blocks.

``` r

set.seed(21)
mu3 <- rbind(c(-0.5, -2.5, 3), c(2.5, 0.5, -3), c(-3.5, 3.5, 0))
hard <- rblocknorm(100, 60, c(0.4, 0.4, 0.2), c(0.3, 0.3, 0.4),
  meanmat = mu3, sigmamat = matrix(sqrt(32), 3, 3)
)
set.seed(1)
pdq <- suppressWarnings(BPDQ(hard$data, K = 3, L = 3, blockdist = "gaussian"))
pd <- BPDQ(hard$data, K = 3, L = 3, blockdist = "gaussian", size_adjust = FALSE)
c(
  BPDQ = cari(hard$rowclass, hard$colclass, pdq$row_mem, pdq$col_mem),
  BPD = cari(hard$rowclass, hard$colclass, pd$row_mem, pd$col_mem)
)
#> BPDQ  BPD 
#>    0    1
```

## Starts and stopping

Each fit runs `nstart` starts (10 by default) and keeps the best one:
the one with the smallest extremal function for the `"sqeuclidean"`,
`"euclidean"` and `"chisquare"` distances, and the one with the largest
classification log-likelihood otherwise. A start that leaves a row or
column cluster empty is discarded and drawn again. Every start is first
run with equal cluster sizes and, under BPDQ, then continued with the
size update.

- `init = "kmeanspp"` (default) seeds the rows and the columns with the
  k-means++ rule; `init = "kmeans"` uses k-means.
- A start stops when the partition no longer changes and the block
  centers change by less than `tol` (relative), or after `maxit`
  iterations.
- `row_mem` and `col_mem` give a starting partition, for example from
  another co-clustering method; a single start is then run from it.

``` r

fit <- BPDQ(sim$data, K = 2, L = 3, blockdist = "gaussian", nstart = 20)
c(iterations = fit$iterations, converged = fit$converged)
#> iterations  converged 
#>          6          1
plot(fit, type = "convergence")
```

![](distances_files/figure-html/unnamed-chunk-5-1.png)

## References

Tortora, Cristina, Paul D. McNicholas, and Francesco Palumbo. 2020. “A
Probabilistic Distance Clustering Algorithm Using Gaussian and Student-t
Multivariate Density Distributions.” *SN Computer Science* 1: 65.
<https://doi.org/10.1007/s42979-020-0067-z>.
