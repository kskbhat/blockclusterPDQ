# Plot a BPDQ fit

Plot a BPDQ fit

## Usage

``` r
# S3 method for class 'BPDQ'
plot(
  x,
  type = c("blockcluster", "distribution", "convergence", "trace", "uncertainty"),
  dec = 4,
  asp = FALSE,
  grayscale = TRUE,
  ...
)
```

## Arguments

- x:

  An object of class `"BPDQ"`.

- type:

  `"blockcluster"` (original and reordered data), `"distribution"`
  (histograms of every block), `"convergence"` (extremal function by
  iteration), `"trace"` (MCMC traces of block means and variances, BBPDQ
  only) or `"uncertainty"` (histograms of 1 - max membership probability
  for rows and columns).

- dec:

  Number of decimals of the block center in the distribution plot.

- asp:

  Logical; keep the aspect ratio of the data in the image plot.

- grayscale:

  Logical; gray (default) or color scale for the image plot.

- ...:

  Further graphical arguments.

## Value

Called for its side effect; returns `x` invisibly.

## Examples

``` r
set.seed(1)
sim <- rblocknorm(60, 30, c(0.5, 0.5), c(0.3, 0.3, 0.4),
  meanmat = matrix(c(-2, 2, 0, 0, 2, -2), nrow = 2)
)
fit <- BPDQ(sim$data, K = 2, L = 3)
plot(fit, type = "blockcluster")

plot(fit, type = "distribution")
```
