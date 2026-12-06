# Plot a Bayesian block clustering

Plots of the posterior draws of a fit from
[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md),
together with all the plots of
[`plot.BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/plot.BPDQ.md).

## Usage

``` r
# S3 method for class 'BBPDQ'
plot(
  x,
  type = c("intervals", "density", "trace", "blocks", "distribution", "convergence",
    "uncertainty"),
  ...
)
```

## Arguments

- x:

  A fit from
  [`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md).

- type:

  Type of plot:

  `"intervals"`

  :   posterior means and 95\\ block means and variances (default);

  `"density"`

  :   a histogram of the posterior draws of every block mean;

  `"trace"`

  :   the posterior draws of every block mean and variance in the order
      drawn;

  `"blocks"`, `"distribution"`, `"convergence"`, `"uncertainty"`

  :   as in
      [`plot.BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/plot.BPDQ.md);
      `"uncertainty"` shows the assignment probabilities over the
      posterior draws.

- ...:

  Further arguments passed to
  [`plot.BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/plot.BPDQ.md).

## Value

Called for its side effect; returns `x` invisibly.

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

plot(bfit, type = "blocks")
```
