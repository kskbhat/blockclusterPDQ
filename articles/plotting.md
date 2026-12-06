# Plotting BPDQ fits

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) for a fit from
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
or
[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
has five types. This article shows each of them on simulated data.

``` r

library(blockclusterPDQ)
set.seed(5)
mu <- rbind(c(-0.5, -2.5, 3), c(2.5, 0.5, -3))
sim <- rblocknorm(80, 50, c(0.5, 0.5), c(0.3, 0.3, 0.4),
  meanmat = mu, sigmamat = matrix(1.5, 2, 3)
)
fit <- BPDQ(sim$data, K = 2, L = 3, blockdist = "gaussian")
```

## Original and reordered data

`type = "blocks"` (the default) shows the data before and after
reordering the rows and columns by cluster. `grayscale = FALSE` uses a
color scale.

``` r

plot(fit)
```

![](plotting_files/figure-html/unnamed-chunk-3-1.png)

``` r

plot(fit, grayscale = FALSE)
```

![](plotting_files/figure-html/unnamed-chunk-3-2.png)

## Distribution of each block

`type = "distribution"` draws a histogram of the entries in each block
with its fitted center.

``` r

plot(fit, type = "distribution")
```

![](plotting_files/figure-html/unnamed-chunk-4-1.png)

## Convergence

`type = "convergence"` traces the extremal principle over the iterations
of the final run.

``` r

plot(fit, type = "convergence")
```

![](plotting_files/figure-html/unnamed-chunk-5-1.png)

## Membership uncertainty

`type = "uncertainty"` shows one minus the largest membership
probability of each row and column.

``` r

plot(fit, type = "uncertainty")
```

![](plotting_files/figure-html/unnamed-chunk-6-1.png)

## Posterior draws

For a fit from
[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md),
`type = "trace"` shows the draws of every block mean and variance.

``` r

bfit <- BBPDQ(sim$data, K = 2, L = 3)
plot(bfit, type = "trace")
```

![](plotting_files/figure-html/unnamed-chunk-7-1.png)
