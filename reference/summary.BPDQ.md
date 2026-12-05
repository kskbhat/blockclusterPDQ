# Summarize a BPDQ fit

Summarize a BPDQ fit

## Usage

``` r
# S3 method for class 'BPDQ'
summary(object, ...)
```

## Arguments

- object:

  An object of class `"BPDQ"`.

- ...:

  Unused.

## Value

An object of class `summary.BPDQ` with cluster sizes, block parameters,
run history and, for BBPDQ, the posterior summary (mean, sd, 95%
credible interval, effective sample size and R-hat for every block mean
and variance).

## Examples

``` r
set.seed(1)
sim <- rblocknorm(60, 30, c(0.5, 0.5), c(0.3, 0.3, 0.4),
  meanmat = matrix(c(-2, 2, 0, 0, 2, -2), nrow = 2)
)
fit <- BPDQ(sim$data, K = 2, L = 3)
summary(fit)
#> BPDQ summary: method PDBQ, distance sqeuclidean, pdq, stop rule 'objective', selection 'objective'
#> Objective 1.38093, JDF 0.302304, 4 iterations, converged: TRUE
#> 
#> Blocks (parameters on the original data scale):
#>  row_cluster col_cluster n_rows n_cols       mu
#>            1           1     30      5 -0.04012
#>            2           1     30      5  0.21614
#>            1           2     30     14 -2.03364
#>            2           2     30     14  1.99227
#>            1           3     30     11  1.98223
#>            2           3     30     11 -2.06950
#> 
#> Mean membership uncertainty (1 - max p): rows 0.074, columns 0.202
```
