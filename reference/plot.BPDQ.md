# Plot a block clustering

Plots for fits from
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md).
Fits from
[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
have further plots of the posterior draws; see
[`plot.BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/plot.BBPDQ.md).

## Usage

``` r
# S3 method for class 'BPDQ'
plot(
  x,
  type = c("blocks", "distribution", "convergence", "uncertainty"),
  grayscale = TRUE,
  digits = 2,
  ...
)
```

## Arguments

- x:

  A fit from
  [`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md).

- type:

  Type of plot:

  `"blocks"`

  :   the data before and after reordering the rows and columns by
      cluster (default);

  `"distribution"`

  :   a histogram of the entries of every block, with its center;

  `"convergence"`

  :   the extremal function at every iteration of the selected start;

  `"uncertainty"`

  :   histograms of one minus the largest membership probability of the
      rows and of the columns.

- grayscale:

  Logical; gray (default) or color scale in the `"blocks"` plot.

- digits:

  Number of decimals of the block center in the `"distribution"` plot.

- ...:

  Further graphical arguments for the `"convergence"` plot.

## Value

Called for its side effect; returns `x` invisibly.

## See also

[`summary.BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/summary.BPDQ.md),
[`plot.BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/plot.BBPDQ.md).

## Examples

``` r
set.seed(1)
sim <- rblocknorm(60, 30, c(0.5, 0.5), c(0.3, 0.3, 0.4),
  meanmat = matrix(c(-2, 2, 0, 0, 2, -2), nrow = 2)
)
fit <- BPDQ(sim$data, K = 2, L = 3)
plot(fit)

plot(fit, type = "distribution")

plot(fit, type = "convergence")

plot(fit, type = "uncertainty")
```
