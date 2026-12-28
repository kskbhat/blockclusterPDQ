# Known row and column clusters

``` r

library(blockclusterPDQ)
```

Sometimes the clusters of a few rows or columns are known before the
analysis, for example the items of a questionnaire that belong to a
known scale. These known clusters are given to
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
or
[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
in `row_labels` and `col_labels`, with `NA` for the unknown.

``` r

set.seed(2)
sim <- rblocknorm(150, 40, c(0.3, 0.3, 0.4), c(0.5, 0.5),
  meanmat = matrix(c(0, 1, 2, 2, 0, 1), 3)
)
row_known <- rep(NA, 150)
row_known[1:15] <- sim$rowclass[1:15]
col_known <- rep(NA, 40)
col_known[1:8] <- sim$colclass[1:8]
fit <- BPDQ(sim$data, K = 3, L = 2, row_labels = row_known, col_labels = col_known)
fit
#> Block PDQ (BPDQ) clustering, gaussian distance, hard memberships
#> Data: 150 rows, 40 columns; K = 3, L = 2
#> Extremal function: 1.74004 after 2 iterations (converged)
#> Rows in each row cluster:        46 38 66 
#> Columns in each column cluster:  20 20 
#> Block means:
#>         col 1    col 2
#> row 1 0.01361 2.039393
#> row 2 0.99391 0.003696
#> row 3 2.07502 1.026296
all(fit$row_mem[1:15] == row_known[1:15])
#> [1] TRUE
```

## Membership probabilities

Let \\r_k = 1\\ if \\k\\ is the known cluster of a row and \\r_k = 0\\
otherwise, and let \\t\\ be the value of `trust`. The membership
probabilities minimize

\\ (1 - t)\sum_k d_k\\ p_k^2 + t \sum_k d_k\\ (p_k - r_k)^2 \quad
\text{subject to} \quad \sum_k p_k = 1. \\

Differentiating the Lagrangian and equating to zero gives \\p_k - t\\
r_k = c/d_k\\ for a constant \\c\\. Since \\\sum_k p_k = 1\\, \\c = (1 -
t)/\sum_a d_a^{-1}\\, and hence

\\ p_k = t\\ r_k + (1 - t)\\ \frac{1/d_k}{\sum_a 1/d_a}. \\

This is the weighted average of the known cluster and the membership
probability obtained from the data. The same average is used with the
cluster sizes and with the exponential rule.

- `trust = 1` (default): the known clusters do not change.
- `trust` between 0 and 1: the data can change a known cluster. A value
  less than 0.5 is required for this.
- `trust = 0`: the known clusters are used only in the starting
  partitions.

In the first start, the known clusters of the rows are used to group the
columns, and the known clusters of the columns are used to group the
rows. In the second start, every other row and column joins the nearest
known group. The clusters of the remaining starts are renumbered to
agree with the known clusters.

## Example with few columns

In this example there are five row clusters and only 15 columns, and the
clusters of 10% of the rows are known.

``` r

mu <- matrix(c(0, 0.5, 1, 1.5, 2, 2, 1.5, 1, 0.5, 0, 1, 0, 2, 0.5, 1.5), 5)
res <- t(sapply(1:6, function(s) {
  set.seed(s)
  sim <- rblocknorm(200, 15, rep(0.2, 5), c(0.3, 0.3, 0.4), mu)
  known <- sim$rowclass
  known[sample(200, 180)] <- NA
  f0 <- BPDQ(sim$data, 5, 3, rule = "exp")
  f1 <- BPDQ(sim$data, 5, 3, rule = "exp", row_labels = known)
  c(
    without = cari(sim$rowclass, sim$colclass, f0$row_mem, f0$col_mem),
    with = cari(sim$rowclass, sim$colclass, f1$row_mem, f1$col_mem)
  )
}))
round(rbind(res, mean = colMeans(res)), 3)
#>      without  with
#>        0.772 0.804
#>        0.719 0.756
#>        0.785 0.811
#>        0.679 0.756
#>        0.672 0.714
#>        0.716 0.774
#> mean   0.724 0.769
```

## Wrong known clusters

Here the known clusters of the first five rows are wrong.

``` r

set.seed(2)
sim <- rblocknorm(150, 40, c(0.3, 0.3, 0.4), c(0.5, 0.5),
  meanmat = matrix(c(0, 2, 4, 4, 0, 2), 3)
)
known <- rep(NA, 150)
known[1:20] <- sim$rowclass[1:20]
known[1:5] <- sim$rowclass[1:5] %% 3 + 1
sapply(c(1, 0.5, 0.2), function(t) {
  fit <- BPDQ(sim$data, 3, 2, row_labels = known, trust = t)
  c(trust = t, corrected = sum(fit$row_mem[1:5] == sim$rowclass[1:5]))
})
#>           [,1] [,2] [,3]
#> trust        1  0.5  0.2
#> corrected    0  0.0  5.0
```

With `trust = 1` the wrong clusters are kept, and with a small value of
`trust` they are corrected by the data.
