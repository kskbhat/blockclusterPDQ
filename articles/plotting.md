# Plots of BPDQ clustering

``` r

library(blockclusterPDQ)
set.seed(5)
mu <- rbind(c(-0.5, -2.5, 3), c(2.5, 0.5, -3))
sim <- rblocknorm(80, 50, c(0.5, 0.5), c(0.3, 0.3, 0.4), meanmat = mu, sigmamat = 1.5)
fit <- BPDQ(sim$data, K = 2, L = 3)
```

## Blockcluster plot

The blockcluster plot shows the original data and the data arranged by
the row and column clusters. The lines separate the clusters.

``` r

plot(fit)
```

![](plotting_files/figure-html/unnamed-chunk-2-1.png)

With `grayscale = FALSE` the plot is in color.

``` r

plot(fit, grayscale = FALSE)
```

![](plotting_files/figure-html/unnamed-chunk-3-1.png)

## Distribution plot

The distribution plot has the histogram of the entries of every block
with its center.

``` r

plot(fit, type = "distribution")
```

![](plotting_files/figure-html/unnamed-chunk-4-1.png)

## Convergence plot

This plot shows the extremal function at every iteration. Here the
algorithm is started from a random partition to get more iterations.

``` r

fit2 <- BPDQ(sim$data,
  K = 2, L = 3, rule = "exp", membership = "fuzzy",
  row_mem = rep_len(1:2, 80), col_mem = rep_len(1:3, 50)
)
plot(fit2, type = "convergence")
```

![](plotting_files/figure-html/unnamed-chunk-5-1.png)

## Uncertainty plot

One minus the largest membership probability measures the uncertainty of
the cluster of a row or column.

``` r

plot(fit, type = "uncertainty")
```

![](plotting_files/figure-html/unnamed-chunk-6-1.png)

## Plots of Bayesian BPDQ clustering

For
[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
the default plot has the posterior means and the 95% credible intervals
of the block parameters.

``` r

bfit <- BBPDQ(sim$data, K = 2, L = 3)
plot(bfit)
```

![](plotting_files/figure-html/unnamed-chunk-7-1.png)

The posterior draws are shown by histograms and by trace plots.

``` r

plot(bfit, type = "density")
```

![](plotting_files/figure-html/unnamed-chunk-8-1.png)

``` r

plot(bfit, type = "trace")
```

![](plotting_files/figure-html/unnamed-chunk-8-2.png)
