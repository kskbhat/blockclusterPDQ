# Plot Bayesian BPDQ clustering

Plots of the posterior distribution obtained by
[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md).
All the plots of
[`plot.BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/plot.BPDQ.md)
are also available.

## Usage

``` r
# S3 method for class 'BBPDQ'
plot(
  x,
  type = c("intervals", "density", "trace", "blockcluster", "distribution",
    "convergence", "uncertainty"),
  ...
)
```

## Arguments

- x:

  An object returned by
  [`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md).

- type:

  Type of plot:

  `"intervals"`

  :   Posterior means and 95\\ block means and variances (default).

  `"density"`

  :   Histograms of the posterior draws of the block means.

  `"trace"`

  :   Posterior draws of the block means and variances in the order in
      which they are drawn.

  `"blockcluster"`, `"distribution"`, `"convergence"`, `"uncertainty"`

  :   The plots of
      [`plot.BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/plot.BPDQ.md).
      The `"uncertainty"` plot uses the assignment probabilities.

- ...:

  Further arguments passed to
  [`plot.BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/plot.BPDQ.md).

## Value

`x`, invisibly. The function is called for the plot.

## See also

[`summary.BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/summary.BBPDQ.md),
[`plot.BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/plot.BPDQ.md).

## Examples

``` r
set.seed(1)
sim <- rblocknorm(60, 30, c(0.5, 0.5), c(0.3, 0.3, 0.4),
  meanmat = matrix(c(-2, 2, 0, 0, 2, -2), nrow = 2)
)
bfit <- BBPDQ(sim$data, K = 2, L = 3, ndraws = 500)
plot(bfit)

plot(bfit, type = "density")

plot(bfit, type = "trace")

plot(bfit, type = "blockcluster")
```
