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
| `"binomial"` | \\-\log P(x-1)\\, \\x-1\sim\mathrm{Bin}(m-1,\pi)\\ | ordered categories, one peak per block |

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
#>   0.5931287   0.7096959   0.7264316   1.0000000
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
#>    1    1
```

## Ordered categorical data

For ordered categories, such as Likert answers, `X` holds category codes
\\1, \ldots, m\\ or factors with common levels; `std` is not used. The
`"binomial"` distance models the codes of a block as \\1 +
\mathrm{Bin}(m-1, \pi)\\, and the distance of an entry is \\-\log
P(x-1)\\. The estimate of \\\pi\\ is the block mean code minus 1,
divided by \\m-1\\.
[`rblockbinom()`](https://kskbhat.github.io/blockclusterPDQ/reference/rblockbinom.md)
simulates such data.

``` r

set.seed(4)
likert <- rblockbinom(120, 40, c(0.5, 0.5), c(0.5, 0.5),
  probmat = matrix(c(0.2, 0.6, 0.8, 0.4), 2), m = 5
)
fit <- BPDQ(likert$data, K = 2, L = 2, blockdist = "binomial")
cari(likert$rowclass, likert$colclass, fit$row_mem, fit$col_mem)
#> [1] 1
round(fit$params$prob, 2)
#>      [,1] [,2]
#> [1,] 0.79 0.19
#> [2,] 0.39 0.60
```

``` r

plot(fit, type = "distribution")
```

![](distances_files/figure-html/unnamed-chunk-6-1.png)

A binomial block has a single peak, so it does not suit polarized blocks
in which most answers sit at the two ends of the scale. The distance is
also bounded, so the size update of BPDQ can let one cluster absorb the
others. When it empties a cluster, the equal-size (BPD) solution of that
start is kept, and the fit reports `size_adjust = FALSE`.

## Membership rules

`rule` sets how a membership probability depends on the distance
\\d\_{ik}\\ of row \\i\\ to row cluster \\k\\ and on the cluster size
\\q_k\\ (likewise for columns):

- `rule = "pd"` (default): \\p\_{ik} \propto q_k / d\_{ik}^{\gamma}\\,
  the power principle of Iyigun (2008); \\\gamma = 1\\ is PD clustering,
  and the sizes are \\q_k \propto (\sum\_{i\in k}
  d\_{ik}^{\gamma})^{1/2}\\.
- `rule = "exp"`: \\p\_{ik} \propto q_k \exp(-\gamma d\_{ik})\\, the
  exponential principle of Iyigun (2008) with cluster sizes. Minimizing
  \\\sum p\_{ik} d\_{ik} + \sum p\_{ik}\log(p\_{ik}/q_k)\\ subject to
  \\\sum_k q_k = 1\\ gives \\q_k = \sum_i p\_{ik}/n\\, the share of rows
  in cluster \\k\\.

With hard memberships and the `"pd"` sizes, the extremal function at the
optimal sizes is \\(\sum_k \sqrt{S_k})^2/n\\, where \\S_k\\ is the
distance sum of cluster \\k\\. Merging two clusters lowers it when
\\S\_{ab} \< S_a + S_b + 2\sqrt{S_a S_b}\\, that is, when merging less
than doubles their distance sum. Overlapping clusters therefore tend to
merge under the `"pd"` size update; the fit then keeps the equal-size
solution and reports `size_adjust = FALSE`. The `"exp"` rule has no such
tendency.

``` r

set.seed(4)
sim <- rblocknorm(150, 40, c(0.2, 0.3, 0.5), c(0.3, 0.7),
  meanmat = matrix(c(0, 1, 2, 2, 0, 1), 3),
  sigmamat = matrix(c(0.5, 1, 2, 2, 0.5, 1), 3)
)
pd <- BPDQ(sim$data, K = 3, L = 2, blockdist = "gaussian")
ex <- BPDQ(sim$data, K = 3, L = 2, blockdist = "gaussian", rule = "exp")
rbind(
  pd = c(cari = cari(sim$rowclass, sim$colclass, pd$row_mem, pd$col_mem),
         size_adjust = pd$size_adjust),
  exp = c(cari = cari(sim$rowclass, sim$colclass, ex$row_mem, ex$col_mem),
          size_adjust = ex$size_adjust)
)
#>          cari size_adjust
#> pd  0.6222453           0
#> exp 1.0000000           1
```

`gamma` sharpens (`> 1`) or softens (`< 1`) the memberships. Under
`"pd"` with equal sizes it changes the probabilities but not the
partition.

## Starts and stopping

Each fit runs `nstart` starts (10 by default) and keeps the best one:
the one with the smallest extremal function for the `"sqeuclidean"` and
`"euclidean"` distances, and the one with the largest classification
log-likelihood otherwise. A start that leaves a row or column cluster
empty is discarded and drawn again. Every start is first run with equal
cluster sizes and, under BPDQ, then continued with the size update.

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
#>          2          1
plot(fit, type = "convergence")
```

![](distances_files/figure-html/unnamed-chunk-8-1.png)

## References

Iyigun, Cem. 2008. “Probabilistic Distance Clustering.” PhD thesis,
Rutgers, The State University of New Jersey.
<https://doi.org/10.7282/T3JW8F81>.

Tortora, Cristina, Paul D. McNicholas, and Francesco Palumbo. 2020. “A
Probabilistic Distance Clustering Algorithm Using Gaussian and Student-t
Multivariate Density Distributions.” *SN Computer Science* 1: 65.
<https://doi.org/10.1007/s42979-020-0067-z>.
