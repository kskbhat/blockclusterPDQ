# Block distances and options

``` r

library(blockclusterPDQ)
```

This vignette explains the block distances of
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
and the other options: Block Cluster Collapse and its correction,
cluster sizes, the exponential membership rule, ordered categories and
known clusters. The methods are given in Bhat Kapu and Kiruthika (2025).

## Block distances

| `blockdist` | Distance \\d\_{kl}(x\_{ij})\\ | Block parameters |
|----|----|----|
| `"gaussian"` | \\\ln\\M(x\_{ij}) / f(x\_{ij}; \mu\_{kl}, \sigma^2\_{kl})\\\\, \\f\\ Gaussian | \\\mu\_{kl}\\, \\\sigma^2\_{kl}\\ |
| `"t"` | \\\ln\\M(x\_{ij}) / f(x\_{ij}; \mu\_{kl}, \sigma^2\_{kl}, v\_{kl})\\\\, \\f\\ location-scale \\t\\ | \\\mu\_{kl}\\, \\\sigma^2\_{kl}\\, \\v\_{kl}\\ |
| `"sqeuclidean"` | \\(x\_{ij} - \mu\_{kl})^2\\ | \\\mu\_{kl}\\ |
| `"sqmahalanobis"` | \\(x\_{ij} - \mu\_{kl})^2 / \sigma^2\_{kl}\\ | \\\mu\_{kl}\\, \\\sigma^2\_{kl}\\ |
| `"binomial"` | \\\ln\\M(x\_{ij}) / f(x\_{ij}; \pi\_{kl})\\\\, \\f\\ binomial | \\\pi\_{kl}\\ |

In the probabilistic distances, \\M(x\_{ij})\\ is the maximum of the
density of \\x\_{ij}\\ over all the blocks. The block in which
\\x\_{ij}\\ has the highest density has distance zero, and the other
blocks have positive distances. The variance is a part of the density.
So a block with a large variance has a small density and a large
distance, and it does not absorb the other blocks.

## Block Cluster Collapse

In the BPDQ algorithm with fuzzy memberships, all the blocks can move
towards the same center when the blocks overlap. The algorithm then
converges to fewer clusters than requested, which is called Block
Cluster Collapse. In the next example the fuzzy algorithm is used with
different block standard deviations.

``` r

mu <- rbind(c(-0.5, -2.5, 3), c(2.5, 0.5, -3), c(-3.5, 3.5, 0))
distances <- c("gaussian", "t", "sqeuclidean", "sqmahalanobis")
compare <- function(sd, ...) {
  set.seed(21)
  sim <- rblocknorm(100, 100, c(0.4, 0.4, 0.2), c(0.3, 0.3, 0.4), mu, sd)
  sapply(distances, function(b) {
    fit <- suppressWarnings(BPDQ(sim$data, K = 3, L = 3, blockdist = b, nstart = 3, ...))
    round(cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem), 2)
  })
}
rbind(
  "sd = 1" = compare(1, membership = "fuzzy"),
  "sd = 3" = compare(3, membership = "fuzzy"),
  "sd = 6" = compare(6, membership = "fuzzy")
)
#>        gaussian    t sqeuclidean sqmahalanobis
#> sd = 1     1.00 1.00        1.00             1
#> sd = 3     1.00 1.00        0.03             0
#> sd = 6     0.04 0.04        0.00             0
```

The squared distances collapse first. The probabilistic distances
collapse later, because the variance is a part of the distance.

The collapse is corrected with hard memberships, which are the default.
Every row and column is assigned to its most probable cluster inside the
iterations, and the membership probabilities are calculated at the
solution.

``` r

rbind(
  "sd = 1" = compare(1),
  "sd = 3" = compare(3),
  "sd = 6" = compare(6),
  "sd = 8" = compare(8)
)
#>        gaussian    t sqeuclidean sqmahalanobis
#> sd = 1     1.00 1.00        1.00          1.00
#> sd = 3     1.00 1.00        1.00          1.00
#> sd = 6     1.00 1.00        1.00          1.00
#> sd = 8     0.98 0.98        0.98          0.76
```

## Data with outliers

The \\t\\ distance has degrees of freedom \\v\_{kl}\\ for every block. A
small value of \\v\_{kl}\\ gives a small weight to the outliers.

``` r

set.seed(5)
z <- sample(1:2, 100, TRUE)
w <- sample(1:3, 60, TRUE)
X <- rbind(c(0, 3, -3), c(3, 0, -3))[z, w] + matrix(rt(100 * 60, df = 2), 100)
fit <- BPDQ(X, K = 2, L = 3, blockdist = "t", nstart = 3)
cari(z, w, fit$row_mem, fit$col_mem)
#> [1] 1
round(fit$params$df, 1)
#>      [,1] [,2] [,3]
#> [1,]  2.2  2.0  2.1
#> [2,]  2.4  1.8  2.2
```

## Cluster sizes

With `size_adjust = TRUE` (BPDQ) the cluster sizes are estimated, and
with `size_adjust = FALSE` (BPD) they are kept equal. BPD clustering can
be used when the clusters have approximately equal sizes. When the
overlap is strong, the size update can make a cluster empty. In that
case the BPD solution is returned and the result has
`size_adjust = FALSE`.

## Exponential membership rule

In BPDQ clustering the membership probability is inversely proportional
to the distance. With `rule = "exp"` it decreases exponentially with the
distance,

\\ p\_{k\cdot}(\mathbf{x}\_{i\cdot}) \propto q\_{k\cdot} \exp\\-\gamma\\
d\_{k\cdot}(\mathbf{x}\_{i\cdot})\\, \\

and the cluster size \\q\_{k\cdot}\\ is the mean membership probability
of the cluster. This rule keeps the clusters separate even with fuzzy
memberships.

``` r

rbind(
  "sd = 3" = compare(3, rule = "exp", membership = "fuzzy"),
  "sd = 6" = compare(6, rule = "exp", membership = "fuzzy"),
  "sd = 8" = compare(8, rule = "exp", membership = "fuzzy")
)
#>        gaussian    t sqeuclidean sqmahalanobis
#> sd = 3     1.00 1.00        1.00          1.00
#> sd = 6     1.00 1.00        1.00          1.00
#> sd = 8     0.98 0.98        0.98          0.98
```

## Ordered categories

For ordered categories \\1, \ldots, m\\, such as the answers to Likert
items, the binomial distance can be used. In block \\(k, l)\\,
\\x\_{ij} - 1\\ is binomial with \\m - 1\\ trials and probability
\\\pi\_{kl}\\. The data can be category codes or factors with common
levels.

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

![](distances_files/figure-html/unnamed-chunk-7-1.png)

## Known clusters

When the clusters of some rows or columns are known, they are given in
`row_labels` or `col_labels`, with `NA` for the unknown. Here the
clusters of eight columns are known.

``` r

set.seed(2)
sim <- rblocknorm(150, 40, c(0.3, 0.3, 0.4), c(0.5, 0.5),
  meanmat = matrix(c(0, 1, 2, 2, 0, 1), 3)
)
known <- rep(NA, 40)
known[1:8] <- sim$colclass[1:8]
fit <- BPDQ(sim$data, K = 3, L = 2, col_labels = known)
all(fit$col_mem[1:8] == known[1:8])
#> [1] TRUE
cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem)
#> [1] 1
```

With `trust` less than one, the data can change the known clusters.

## References

Bhat Kapu, Shrikrishna, and C Kiruthika. 2025. *Block Probabilistic
Distance Clustering: A Unified Framework and Evaluation*.
<https://doi.org/10.21203/rs.3.rs-6973596/v1>.
