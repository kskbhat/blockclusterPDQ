# Print and summarize Bayesian BPDQ clustering

Methods for the objects returned by
[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md).

## Usage

``` r
# S3 method for class 'BBPDQ'
print(x, ...)

# S3 method for class 'BBPDQ'
summary(object, ...)

# S3 method for class 'summary.BBPDQ'
print(x, digits = 4, ...)
```

## Arguments

- x, object:

  An object returned by
  [`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
  or, for `print.summary.BBPDQ()`, its summary.

- ...:

  Further arguments passed to the methods of
  [`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md).

- digits:

  Number of significant digits printed.

## Value

[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `c("summary.BBPDQ", "summary.BPDQ")`: the components of
[`summary.BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/summary.BPDQ.md),
where the block parameters are posterior means and the silhouette is
calculated from the assignment probabilities, and `posterior`, a data
frame with the posterior mean, standard deviation, 95\\ block mean and
variance. The [`print()`](https://rdrr.io/r/base/print.html) methods
return their argument invisibly.

## See also

[`plot.BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/plot.BBPDQ.md).

## Examples

``` r
set.seed(1)
sim <- rblocknorm(60, 30, c(0.5, 0.5), c(0.3, 0.3, 0.4),
  meanmat = matrix(c(-2, 2, 0, 0, 2, -2), nrow = 2)
)
bfit <- BBPDQ(sim$data, K = 2, L = 3, ndraws = 500)
bfit
#> Bayesian Block PDQ (BPDQ) clustering, gaussian distance, hard memberships
#> Data: 60 rows, 30 columns; K = 2, L = 3
#> Extremal function: 1.3647 after 2 iterations (converged)
#> Rows in each row cluster:        30 30 
#> Columns in each column cluster:  14 5 11 
#> Block means (posterior mean):
#>        col 1    col 2  col 3
#> row 1 -2.032 -0.03691  1.984
#> row 2  1.989  0.21375 -2.069
#> 1000 posterior draws in 2 chain(s); summary() gives the credible intervals
summary(bfit)
#> Bayesian Block PDQ (BPDQ) clustering, gaussian distance, hard memberships
#> Data: 60 rows, 30 columns
#> Extremal function: 1.3647 after 2 iterations (converged)
#> 
#> Blocks:
#>  row_cluster col_cluster rows columns       mu sigma2
#>            1           1   30      14 -2.03224  1.017
#>            2           1   30      14  1.98902  1.134
#>            1           2   30       5 -0.03691  1.014
#>            2           2   30       5  0.21375  1.111
#>            1           3   30      11  1.98356  1.133
#>            2           3   30      11 -2.06920  1.018
#> 
#> Total JDF: 0.7559
#> Extended silhouette index: 1.0000 (rows 1.0000, columns 1.0000)
#> 
#> Posterior summary (1000 draws in 2 chain(s)):
#>    parameter     mean      sd     q2.5   q97.5    ess   rhat
#>      mu[1,1] -2.03224 0.04889 -2.12620 -1.9318 1000.0 1.0002
#>  sigma2[1,1]  1.01674 0.06882  0.89210  1.1662  736.5 1.0052
#>      mu[1,2] -0.03691 0.08482 -0.20042  0.1366  951.7 0.9994
#>  sigma2[1,2]  1.01390 0.11850  0.81838  1.2686 1000.0 0.9982
#>      mu[1,3]  1.98356 0.05862  1.86818  2.1023  918.9 1.0005
#>  sigma2[1,3]  1.13293 0.08551  0.97275  1.3086  863.5 1.0033
#>      mu[2,1]  1.98902 0.05369  1.88028  2.0903 1000.0 1.0009
#>  sigma2[2,1]  1.13403 0.07995  0.98466  1.3042  829.2 1.0014
#>      mu[2,2]  0.21375 0.08270  0.04698  0.3714  956.1 0.9985
#>  sigma2[2,2]  1.11149 0.12524  0.89407  1.3844  915.1 1.0014
#>      mu[2,3] -2.06920 0.05552 -2.17458 -1.9580 1000.0 1.0037
#>  sigma2[2,3]  1.01756 0.07963  0.88030  1.1853  881.1 0.9989
```
