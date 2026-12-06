# Summarize a block clustering

Summarize a block clustering

## Usage

``` r
# S3 method for class 'BPDQ'
summary(object, ...)
```

## Arguments

- object:

  An object of class `"BPDQ"` or `"BBPDQ"`.

- ...:

  Unused.

## Value

An object of class `"summary.BPDQ"`: a list with the settings, a table
of the blocks (numbers of rows and columns and the block parameters),
the membership uncertainty of every row and column (one minus the
largest membership probability) and, for
[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md),
the posterior summary.

## Examples

``` r
set.seed(1)
sim <- rblocknorm(60, 30, c(0.5, 0.5), c(0.3, 0.3, 0.4),
  meanmat = matrix(c(-2, 2, 0, 0, 2, -2), nrow = 2)
)
fit <- BPDQ(sim$data, K = 2, L = 3)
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
