# Print and summarize a block clustering

Methods for fits from
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md).
For fits from
[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md),
see
[`summary.BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/summary.BBPDQ.md).

## Usage

``` r
# S3 method for class 'BPDQ'
print(x, ...)

# S3 method for class 'BPDQ'
summary(object, ...)

# S3 method for class 'summary.BPDQ'
print(x, digits = 4, ...)
```

## Arguments

- x, object:

  A fit from
  [`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md),
  or for `print.summary.BPDQ()`, its summary.

- ...:

  Unused.

- digits:

  Number of significant digits in the printed tables.

## Value

[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `"summary.BPDQ"`: a list with the settings, a table of the blocks
(numbers of rows and columns and the block parameters) and the
membership uncertainty of every row and column (one minus the largest
membership probability). The
[`print()`](https://rdrr.io/r/base/print.html) methods return their
argument invisibly.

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
#> Block PDQ clustering, sqeuclidean distance: 60 x 30 data, K = 2, L = 3
#> Objective 1.38093 after 8 iterations (converged)
#> Row cluster counts:    30 30 
#> Column cluster counts: 11 5 14 
#> Block centers:
#>         [,1]    [,2]    [,3]
#> [1,]  1.9822 -0.0401 -2.0336
#> [2,] -2.0695  0.2161  1.9923
summary(fit)
#> Block PDQ clustering, sqeuclidean distance, 60 x 30 data
#> Objective 1.38093 after 8 iterations (converged)
#> 
#> Blocks:
#>  row_cluster col_cluster n_rows n_cols       mu
#>            1           1     30     11  1.98223
#>            2           1     30     11 -2.06950
#>            1           2     30      5 -0.04012
#>            2           2     30      5  0.21614
#>            1           3     30     14 -2.03364
#>            2           3     30     14  1.99227
#> 
#> Mean membership uncertainty: rows 0.074, columns 0.202
```
