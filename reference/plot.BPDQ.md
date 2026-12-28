# Plot BPDQ clustering

Plots of the block clusters obtained by
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md).
For the plots of the posterior draws of
[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
see
[`plot.BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/plot.BBPDQ.md).

## Usage

``` r
# S3 method for class 'BPDQ'
plot(
  x,
  type = c("blockcluster", "distribution", "convergence", "uncertainty"),
  grayscale = TRUE,
  digits = 2,
  ...
)
```

## Arguments

- x:

  An object returned by
  [`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md).

- type:

  Type of plot:

  `"blockcluster"`

  :   Blockcluster plot (default): the data matrix before and after
      arranging the rows and the columns by cluster.

  `"distribution"`

  :   Distribution plot: histogram of the entries of every block with
      its center.

  `"convergence"`

  :   Extremal function at every iteration.

  `"uncertainty"`

  :   Histograms of one minus the largest membership probability of the
      rows and of the columns.

- grayscale:

  Logical. If `TRUE` (default) the blockcluster plot is in gray,
  otherwise in color.

- digits:

  Number of decimals of the block centers in the distribution plot.

- ...:

  Further graphical parameters for the `"convergence"` plot.

## Value

`x`, invisibly. The function is called for the plot.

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
