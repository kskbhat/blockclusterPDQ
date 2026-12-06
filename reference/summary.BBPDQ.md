# Print and summarize a Bayesian block clustering

Methods for fits from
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

  A fit from
  [`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md),
  or for `print.summary.BBPDQ()`, its summary.

- ...:

  Unused.

- digits:

  Number of significant digits in the printed tables.

## Value

[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `c("summary.BBPDQ", "summary.BPDQ")`: the components of
[`summary.BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/summary.BPDQ.md),
with the block table holding posterior means, and `posterior`, a data
frame with the posterior mean, standard deviation, 95\\ block mean and
variance on the data scale. The
[`print()`](https://rdrr.io/r/base/print.html) methods return their
argument invisibly.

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
#> Bayesian block PDQ clustering, gaussian distance: 60 x 30 data, K = 2, L = 3
#> Objective 2.8795 after 2 iterations (converged)
#> Row cluster counts:    30 30 
#> Column cluster counts: 14 11 5 
#> Posterior mean block centers:
#>         [,1]    [,2]    [,3]
#> [1,] -2.0322  1.9844 -0.0374
#> [2,]  1.9890 -2.0707  0.2158
#> 1000 posterior draws in 2 chain(s); see summary() for credible intervals
summary(bfit)
#> Bayesian block PDQ clustering, gaussian distance, 60 x 30 data
#> Objective 2.8795 after 2 iterations (converged)
#> 
#> Blocks:
#>  row_cluster col_cluster n_rows n_cols       mu sigma2
#>            1           1     30     14 -2.03220  1.016
#>            2           1     30     14  1.98900  1.134
#>            1           2     30     11  1.98443  1.134
#>            2           2     30     11 -2.07072  1.013
#>            1           3     30      5 -0.03738  1.013
#>            2           3     30      5  0.21581  1.120
#> 
#> Mean membership uncertainty: rows 0.000, columns 0.000
#> 
#> Posterior summary (1000 draws in 2 chain(s), data scale):
#>    parameter     mean      sd     q2.5  q97.5    ess   rhat
#>      mu[1,1] -2.03220 0.04889 -2.12578 -1.930 1000.0 0.9998
#>  sigma2[1,1]  1.01628 0.06863  0.89210  1.166  857.0 1.0069
#>      mu[1,2]  1.98443 0.06055  1.86963  2.103  948.6 0.9997
#>  sigma2[1,2]  1.13386 0.08946  0.97984  1.323 1000.0 0.9981
#>      mu[1,3] -0.03738 0.08227 -0.20250  0.125  915.9 0.9999
#>  sigma2[1,3]  1.01349 0.11345  0.81011  1.255  861.7 1.0030
#>      mu[2,1]  1.98900 0.05372  1.87800  2.090 1000.0 1.0010
#>  sigma2[2,1]  1.13394 0.08006  0.98466  1.304  841.6 1.0019
#>      mu[2,2] -2.07072 0.05323 -2.17759 -1.967  954.8 0.9986
#>  sigma2[2,2]  1.01291 0.07774  0.87345  1.178  924.8 1.0010
#>      mu[2,3]  0.21581 0.08601  0.05213  0.384 1000.0 1.0027
#>  sigma2[2,3]  1.12043 0.13028  0.90296  1.401  872.9 0.9990
```
