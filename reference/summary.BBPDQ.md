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
#> [1,] -2.0319  1.9843 -0.0378
#> [2,]  1.9891 -2.0712  0.2163
#> 1000 posterior draws in 2 chain(s); see summary() for credible intervals
summary(bfit)
#> Bayesian block PDQ clustering, gaussian distance, 60 x 30 data
#> Objective 2.8795 after 2 iterations (converged)
#> 
#> Blocks:
#>  row_cluster col_cluster n_rows n_cols       mu sigma2
#>            1           1     30     14 -2.03194  1.016
#>            2           1     30     14  1.98906  1.134
#>            1           2     30     11  1.98431  1.133
#>            2           2     30     11 -2.07124  1.014
#>            1           3     30      5 -0.03777  1.013
#>            2           3     30      5  0.21629  1.121
#> 
#> Mean membership uncertainty: rows 0.000, columns 0.000
#> 
#> Posterior summary (1000 draws in 2 chain(s), data scale):
#>    parameter     mean      sd     q2.5   q97.5    ess   rhat
#>      mu[1,1] -2.03194 0.04905 -2.12769 -1.9328 1000.0 1.0006
#>  sigma2[1,1]  1.01600 0.06877  0.89210  1.1662  850.3 1.0082
#>      mu[1,2]  1.98431 0.06041  1.87149  2.1048  947.3 1.0022
#>  sigma2[1,2]  1.13336 0.08971  0.97970  1.3233 1000.0 0.9982
#>      mu[1,3] -0.03777 0.08252 -0.19951  0.1270  905.4 1.0010
#>  sigma2[1,3]  1.01262 0.11245  0.81011  1.2520  869.7 1.0025
#>      mu[2,1]  1.98906 0.05398  1.87732  2.0895 1000.0 1.0002
#>  sigma2[2,1]  1.13421 0.07983  0.98466  1.3042  833.4 1.0019
#>      mu[2,2] -2.07124 0.05278 -2.17758 -1.9693 1000.0 1.0004
#>  sigma2[2,2]  1.01374 0.07811  0.87426  1.1794  914.8 1.0010
#>      mu[2,3]  0.21629 0.08608  0.03681  0.3796 1000.0 1.0017
#>  sigma2[2,3]  1.12131 0.13096  0.90296  1.4056  845.4 0.9989
```
