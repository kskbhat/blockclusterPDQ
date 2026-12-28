# Getting started with blockclusterPDQ

Block clustering, also known as co-clustering, partitions the rows and
the columns of a data matrix simultaneously into homogeneous blocks. The
package `blockclusterPDQ` implements the Block Probabilistic Distance
(BPD) and Block PDQ (BPDQ) clustering of Bhat Kapu and Kiruthika (2025).
The two main functions are:

- [`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
  for BPD and BPDQ clustering;
- [`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
  for Bayesian BPDQ clustering, which also gives credible intervals of
  the block parameters.

``` r

library(blockclusterPDQ)
```

## BPDQ clustering

Let \\\mathbf{X} = \[x\_{ij}\]\_{n \times d}\\ be a data matrix with
\\K\\ row clusters and \\L\\ column clusters. For a given entry
\\x\_{ij}\\, the PDQ block clustering principle is that

\\ \frac{p\_{kl}(x\_{ij})\\ d\_{kl}(x\_{ij})}{q\_{kl}} = D(x\_{ij}) \\

is the same constant for every block cluster \\(k, l)\\. Here
\\p\_{kl}(x\_{ij})\\ is the membership probability, \\d\_{kl}(x\_{ij})\\
is the distance from \\x\_{ij}\\ to the block cluster, \\q\_{kl} =
q\_{k\cdot}\\ q\_{\cdot l}\\ is the size of the block cluster and
\\D(x\_{ij})\\ is the joint distance function (JDF). If the distance to
a block cluster is small, the membership probability is high.

The row and column clusters are assumed to be independent, so that
\\p\_{kl}(x\_{ij}) \approx p\_{k\cdot}(\mathbf{x}\_{i\cdot})\\ p\_{\cdot
l}(\mathbf{x}\_{\cdot j})\\. The rows and the columns are then clustered
one after the other until the extremal function

\\ \mathcal{F} = \sum\_{i,j,k,l}
\frac{p\_{k\cdot}(\mathbf{x}\_{i\cdot})^2\\ p\_{\cdot
l}(\mathbf{x}\_{\cdot j})^2\\ d\_{kl}(x\_{ij})}{q\_{k\cdot}\\ q\_{\cdot
l}} \\

does not change. When all the sizes are equal to one, BPDQ clustering
becomes BPD clustering.

## Example with simulated data

[`rblocknorm()`](https://kskbhat.github.io/blockclusterPDQ/reference/rblocknorm.md)
simulates a data matrix with Gaussian blocks. Here a matrix with three
row clusters and three column clusters is simulated.

``` r

set.seed(2024)
mu <- rbind(c(-0.5, -2.5, 3), c(2.5, 0.5, -3), c(-3.5, 3.5, 0))
sim <- rblocknorm(100, 60, c(0.4, 0.4, 0.2), c(0.3, 0.3, 0.4),
  meanmat = mu, sigmamat = 1.5
)
sim
#> Simulated block data: 100 rows, 60 columns
#> Row cluster sizes:     43 38 19 
#> Column cluster sizes:  16 18 26
```

BPDQ clustering with the Gaussian distance is the default.

``` r

fit <- BPDQ(sim$data, K = 3, L = 3)
fit
#> Block PDQ (BPDQ) clustering, gaussian distance, hard memberships
#> Data: 100 rows, 60 columns; K = 3, L = 3
#> Extremal function: 3.17141 after 2 iterations (converged)
#> Rows in each row cluster:        19 43 38 
#> Columns in each column cluster:  16 26 18 
#> Block means:
#>         col 1    col 2   col 3
#> row 1 -3.4163 -0.05358  3.4496
#> row 2 -0.4929  2.98723 -2.5327
#> row 3  2.4195 -2.87746  0.5747
```

The true clusters are known for simulated data. The Co-clustering
Adjusted Rand Index (CARI) compares them with the estimated clusters,
and it is equal to one when both are the same.

``` r

cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem)
#> [1] 1
```

The blockcluster plot shows the data before and after arranging the rows
and the columns by cluster.

``` r

plot(fit)
```

![](blockclusterPDQ_files/figure-html/unnamed-chunk-5-1.png)

## Output of BPDQ()

The row and column clusters are in `row_mem` and `col_mem`, the
membership probabilities are in `row_prob` and `col_prob`, the cluster
sizes are in `row_size` and `col_size`, and the block parameters are in
`params`.

``` r

head(round(fit$row_prob, 3))
#>       [,1]  [,2]  [,3]
#> [1,] 0.898 0.052 0.050
#> [2,] 0.068 0.092 0.840
#> [3,] 0.047 0.876 0.077
#> [4,] 0.055 0.855 0.089
#> [5,] 0.042 0.895 0.063
#> [6,] 0.047 0.880 0.073
round(fit$row_size, 1)
#> [1] 23.6 39.1 37.3
round(fit$params$mu, 2)
#>       [,1]  [,2]  [,3]
#> [1,] -3.42 -0.05  3.45
#> [2,] -0.49  2.99 -2.53
#> [3,]  2.42 -2.88  0.57
```

[`summary()`](https://rdrr.io/r/base/summary.html) gives the parameters
of all the blocks. It also gives the extended silhouette index, which
can be used to evaluate the clusters when the true clusters are not
known. A higher value indicates better separated clusters.

``` r

summary(fit)
#> Block PDQ (BPDQ) clustering, gaussian distance, hard memberships
#> Data: 100 rows, 60 columns
#> Extremal function: 3.17141 after 2 iterations (converged)
#> 
#> Blocks:
#>  row_cluster col_cluster rows columns       mu sigma2
#>            1           1   19      16 -3.41633  2.274
#>            2           1   43      16 -0.49285  2.289
#>            3           1   38      16  2.41951  2.092
#>            1           2   19      26 -0.05358  2.216
#>            2           2   43      26  2.98723  2.153
#>            3           2   38      26 -2.87746  2.209
#>            1           3   19      18  3.44962  2.066
#>            2           3   43      18 -2.53271  2.183
#>            3           3   38      18  0.57471  2.281
#> 
#> Total JDF: 1.335
#> Extended silhouette index: 0.8370 (rows 0.8340, columns 0.8420)
```

## Bayesian BPDQ clustering

[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
gives the posterior distribution of the block means and variances. See
[`vignette("bayesian", package = "blockclusterPDQ")`](https://kskbhat.github.io/blockclusterPDQ/articles/bayesian.md)
for the details.

``` r

bfit <- BBPDQ(sim$data, K = 3, L = 3)
head(bfit$posterior)
#>     parameter       mean         sd       q2.5      q97.5      ess      rhat
#> 1     mu[1,1]  2.9880196 0.04387799  2.9010524  3.0714513 3757.013 1.0002531
#> 2 sigma2[1,1]  2.1546924 0.09096505  1.9831672  2.3442959 3490.593 1.0009612
#> 3     mu[1,2] -0.4930314 0.05752046 -0.6092674 -0.3767387 4000.000 1.0004283
#> 4 sigma2[1,2]  2.2885381 0.12232205  2.0572167  2.5341542 4000.000 1.0000810
#> 5     mu[1,3] -2.5325100 0.05368387 -2.6392422 -2.4291904 3777.614 0.9998468
#> 6 sigma2[1,3]  2.1834140 0.11155802  1.9788631  2.4097129 3483.622 1.0003972
```

## Choice of the options

- Use the Gaussian distance (default) in general, and `blockdist = "t"`
  when the data have outliers.
- When the block variances are very large, use the exponential rule
  (`rule = "exp"`).
- The default is `membership = "hard"`, in which every row and column is
  assigned to its most probable cluster inside the iterations. With
  `membership = "fuzzy"` the algorithm can converge to a smaller number
  of clusters when the blocks overlap. This is called Block Cluster
  Collapse.
- Use `blockdist = "binomial"` for ordered categories such as Likert
  items.

These options are explained in
[`vignette("distances", package = "blockclusterPDQ")`](https://kskbhat.github.io/blockclusterPDQ/articles/distances.md).

## References

Bhat Kapu, Shrikrishna, and C Kiruthika. 2025. *Block Probabilistic
Distance Clustering: A Unified Framework and Evaluation*.
<https://doi.org/10.21203/rs.3.rs-6973596/v1>.
