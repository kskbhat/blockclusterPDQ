# Semi-supervised block clustering

``` r

library(blockclusterPDQ)
```

Often the cluster of some rows or columns is known before the analysis:
questionnaire items that belong to known scales, genes in known
pathways, a few customers whose segment has been confirmed.
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
and
[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
take such labels through `row_labels` and `col_labels`, and use them in
every stage of the fit. This article explains the rule behind it, how
the labels enter each stage, and when they help.

## Giving the labels

Labels are cluster numbers (from 1 to `K` for rows, 1 to `L` for
columns), or a factor, with `NA` for every row or column whose cluster
is unknown. Rows and columns can be labeled separately or together, and
any number of them can be labeled.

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
#> Block PDQ clustering, sqeuclidean distance: 150 x 40 data, K = 3, L = 2
#> Objective 3.50198 after 3 iterations (converged)
#> Row cluster counts:    46 37 67 
#> Column cluster counts: 20 20 
#> Block centers:
#>        [,1]   [,2]
#> [1,] 0.0136 2.0394
#> [2,] 0.9734 0.0045
#> [3,] 2.0702 1.0106
all(fit$row_mem[1:15] == row_known[1:15])
#> [1] TRUE
```

## The rule: how much to trust a label

Iyigun (2008, Ch. 10) combines a known label with the distances through
one extremal problem. For a labeled row with label indicator \\r_k\\
(\\r_k = 1\\ for its known cluster, 0 otherwise) and reliability
\\\theta \in \[0, 1\]\\, the memberships solve \\ \min\_{p} \\
(1-\theta) \sum_k d_k\\ p_k^2 + \theta \sum_k d_k\\ (p_k - r_k)^2 \quad
\text{subject to} \quad \sum_k p_k = 1 . \\

Step by step:

1.  Lagrangian: \\\mathcal{L} = (1-\theta)\sum_k d_k p_k^2 + \theta
    \sum_k d_k (p_k - r_k)^2 - \lambda(\sum_k p_k - 1)\\.
2.  \\\partial \mathcal{L} / \partial p_k = 2 d_k \left\[(1-\theta)
    p_k + \theta (p_k - r_k)\right\] - \lambda = 2 d_k (p_k - \theta
    r_k) - \lambda = 0\\.
3.  So \\p_k - \theta r_k = c / d_k\\ with \\c = \lambda / 2\\.
4.  Summing over \\k\\: \\1 - \theta = c \sum_m 1 / d_m\\, so \\c =
    (1-\theta) / \sum_m d_m^{-1}\\.
5.  Hence \\ p_k = \theta\\ r_k + (1-\theta)\\ \frac{1/d_k}{\sum_m
    1/d_m} = \theta\\ r_k + (1-\theta)\\ p_k^{\text{PD}} . \\

The membership of a labeled row is a blend of its label and the
membership the data alone would give.
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
applies the same blend to the memberships of either rule (`"pd"` or
`"exp"`), with cluster sizes included. The argument `trust` is
\\\theta\\:

- `trust = 1` (default): the label is fixed; the row never leaves its
  known cluster. This is how the semi-supervised latent block models of
  the blockcluster package treat labels.
- `trust < 1`: the row keeps its label unless the data point clearly
  elsewhere. Inside the iterations a labeled row moves from its label
  \\a\\ to cluster \\b\\ only when \\(1-\theta)(p_b - p_a) \> \theta\\,
  which needs \\\theta \< 1/2\\.
- `trust = 0`: the labels only guide the starts.

## How the labels enter the fit

**Starts.** Each start must agree with the labels, and a good start
matters more than usual, because fixing labels on a start that has
grouped the rows differently leaves a fit that fights its own labels.

- Start 1 groups the labeled side by its labels and the other side by
  its profile over those groups. With known columns, for instance, each
  row is summarized by its means over the known column groups, and the
  rows are clustered on that profile.
- Start 2 puts every unlabeled row (column) into the labeled group it is
  nearest to on average, when every cluster has at least one label.
- Every other start is a random k-means++ start whose clusters are first
  renumbered to agree best with the labels, and only then are the labels
  fixed.

**Iterations.** In every row and column step, labeled objects get the
membership \\\theta r + (1-\theta) p\\ above, so the block parameters
are always estimated with the labeled objects where they belong.

**Results.** `row_prob` and `col_prob` include the labels, `row_mem` and
`col_mem` respect them, and the fit stores `row_labels`, `col_labels`
and `trust`.
[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
uses the labels in the point estimate and in every posterior assignment
draw.

## When labels help

Labels cannot improve a fit that is already as accurate as the data
allow. They help where the unsupervised search struggles: many clusters,
weak signal, few columns. The next example has five row clusters, three
column clusters and only 15 columns; 10% of the rows are labeled.

``` r

M <- matrix(c(0, 0.5, 1, 1.5, 2, 2, 1.5, 1, 0.5, 0, 1, 0, 2, 0.5, 1.5), 5)
res <- t(vapply(1:6, function(s) {
  set.seed(s)
  sim <- rblocknorm(200, 15, rep(0.2, 5), c(0.3, 0.3, 0.4), M)
  known <- sim$rowclass
  known[sample(200, 180)] <- NA
  f0 <- BPDQ(sim$data, 5, 3, blockdist = "gaussian", rule = "exp")
  f1 <- BPDQ(sim$data, 5, 3, blockdist = "gaussian", rule = "exp", row_labels = known)
  c(
    unsupervised = cari(sim$rowclass, sim$colclass, f0$row_mem, f0$col_mem),
    rows_10pct = cari(sim$rowclass, sim$colclass, f1$row_mem, f1$col_mem)
  )
}, numeric(2)))
round(rbind(res, mean = colMeans(res)), 3)
#>      unsupervised rows_10pct
#>             0.772      0.804
#>             0.719      0.756
#>             0.785      0.811
#>             0.679      0.756
#>             0.672      0.714
#>             0.716      0.774
#> mean        0.724      0.769
```

The labeled rows anchor the clusters, so the unlabeled rows are grouped
more accurately as well.

## Wrong labels and `trust`

A label can be wrong. Here five of twenty labels name the wrong cluster.

``` r

set.seed(2)
sim <- rblocknorm(150, 40, c(0.3, 0.3, 0.4), c(0.5, 0.5),
  meanmat = matrix(c(0, 2, 4, 4, 0, 2), 3)
)
known <- rep(NA, 150)
known[1:20] <- sim$rowclass[1:20]
known[1:5] <- sim$rowclass[1:5] %% 3 + 1
sapply(c(1, 0.5, 0.2), function(th) {
  fit <- BPDQ(sim$data, 3, 2, row_labels = known, trust = th)
  c(trust = th, wrong_labels_corrected = sum(fit$row_mem[1:5] == sim$rowclass[1:5]))
})
#>                        [,1] [,2] [,3]
#> trust                     1  0.5  0.2
#> wrong_labels_corrected    0  0.0  5.0
```

With `trust = 1` the wrong labels are kept; with `trust = 0.2` the data
correct all five. Use `trust = 1` for labels that are certain, and a
value below 1/2 when some labels may be wrong.

## Comparison with blockcluster

The archived blockcluster package (version 4.5.5) also offers
semi-supervised co-clustering, for latent block models. It fixes the
known labels after each expectation step and estimates only the unknown
ones.
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
differs in four ways:

|  | blockcluster | [`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md) |
|----|----|----|
| Labels | 0-based, `-1` unknown | 1-based or factor, `NA` unknown |
| Starts | random, labels ignored | label-guided starts; random starts renumbered to the labels |
| Hard (classification) algorithm | labels set at construction are overwritten by the random start and are not restored | labels kept in every step |
| Trust | labels always fixed | `trust` between 0 and 1 |

## References

Iyigun, C. (2008). *Probabilistic Distance Clustering*. PhD thesis,
Rutgers, The State University of New Jersey.
<https://doi.org/10.7282/T3JW8F81>

Iovleff, S. and Singh Bhatia, P. (2024). *blockcluster: Co-Clustering
Package for Binary, Categorical, Contingency and Continuous Data-Sets*.
R package version 4.5.5 (archived).
