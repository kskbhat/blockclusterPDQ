# Print and summarize BPDQ clustering

Methods for the objects returned by
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md).
For
[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
see
[`summary.BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/summary.BBPDQ.md).

## Usage

``` r
# S3 method for class 'BPDQ'
print(x, digits = 4, ...)

# S3 method for class 'BPDQ'
summary(object, ...)

# S3 method for class 'summary.BPDQ'
print(x, digits = 4, ...)
```

## Arguments

- x, object:

  An object returned by
  [`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
  or, for `print.summary.BPDQ()`, its summary.

- digits:

  Number of significant digits printed.

- ...:

  Not used.

## Value

[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `"summary.BPDQ"`, which is a list with the settings, `blocks` (a
data frame with the size and the parameters of every block),
`silhouette` (mean row width, mean column width and extended silhouette
index), `jdf` (total JDF) and `row_uncertainty` and `col_uncertainty`
(one minus the largest membership probability). The
[`print()`](https://rdrr.io/r/base/print.html) methods return their
argument invisibly.

## Details

The summary has the extended silhouette index of Bhat Kapu and Kiruthika
(2025), which measures the quality of a block clustering when the true
clusters are not known. The silhouette width of row \\i\\ in row cluster
\\k\\ is \$\$S(x\_{i\cdot}) = \frac{p\_{k\cdot}(x\_{i\cdot}) - \max\_{a
\neq k} p\_{a\cdot}(x\_{i\cdot})}{p\_{k\cdot}(x\_{i\cdot}) + \max\_{a
\neq k} p\_{a\cdot}(x\_{i\cdot})},\$\$ and the width of a column is
defined in the same way. The extended silhouette index is the average of
the mean row width and the mean column width with weights \\n\\ and
\\d\\. A higher value indicates better separated block clusters.

## References

Bhat Kapu, S. and Kiruthika, C. (2025). Block Probabilistic Distance
Clustering: A Unified Framework and Evaluation. Research Square,
preprint.
[doi:10.21203/rs.3.rs-6973596/v1](https://doi.org/10.21203/rs.3.rs-6973596/v1)

## See also

[`plot.BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/plot.BPDQ.md).

## Examples

``` r
set.seed(1)
sim <- rblocknorm(60, 30, c(0.5, 0.5), c(0.3, 0.3, 0.4),
  meanmat = matrix(c(-2, 2, 0, 0, 2, -2), nrow = 2)
)
fit <- BPDQ(sim$data, K = 2, L = 3)
fit
#> Block PDQ (BPDQ) clustering, gaussian distance, hard memberships
#> Data: 60 rows, 30 columns; K = 2, L = 3
#> Extremal function: 1.3647 after 2 iterations (converged)
#> Rows in each row cluster:        30 30 
#> Columns in each column cluster:  14 5 11 
#> Block means:
#>        col 1    col 2  col 3
#> row 1 -2.034 -0.04012  1.982
#> row 2  1.992  0.21614 -2.070
summary(fit)
#> Block PDQ (BPDQ) clustering, gaussian distance, hard memberships
#> Data: 60 rows, 30 columns
#> Extremal function: 1.3647 after 2 iterations (converged)
#> 
#> Blocks:
#>  row_cluster col_cluster rows columns       mu sigma2
#>            1           1   30      14 -2.03364  1.020
#>            2           1   30      14  1.99227  1.132
#>            1           2   30       5 -0.04012  1.014
#>            2           2   30       5  0.21614  1.120
#>            1           3   30      11  1.98223  1.134
#>            2           3   30      11 -2.06950  1.017
#> 
#> Total JDF: 0.7559
#> Extended silhouette index: 0.8890 (rows 0.9286, columns 0.8099)
```
