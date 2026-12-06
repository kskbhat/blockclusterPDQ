# Plot a block clustering

Plot a block clustering

## Usage

``` r
# S3 method for class 'BPDQ'
plot(
  x,
  type = c("blocks", "distribution", "convergence", "uncertainty", "trace"),
  grayscale = TRUE,
  digits = 2,
  ...
)
```

## Arguments

- x:

  An object of class `"BPDQ"` or `"BBPDQ"`.

- type:

  `"blocks"` (the data before and after reordering by cluster),
  `"distribution"` (a histogram of every block), `"convergence"`
  (extremal function by iteration), `"uncertainty"` (histograms of one
  minus the largest membership probability of the rows and columns) or
  `"trace"` (posterior draws of the block means and variances,
  [`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
  only).

- grayscale:

  Logical; gray (default) or color scale in the `"blocks"` plot.

- digits:

  Number of decimals of the block center in the `"distribution"` plot.

- ...:

  Further graphical arguments for the `"convergence"` plot.

## Value

Called for its side effect; returns `x` invisibly.

## Examples

``` r
set.seed(1)
sim <- rblocknorm(60, 30, c(0.5, 0.5), c(0.3, 0.3, 0.4),
  meanmat = matrix(c(-2, 2, 0, 0, 2, -2), nrow = 2)
)
fit <- BPDQ(sim$data, K = 2, L = 3)
plot(fit)

plot(fit, type = "distribution")
```
