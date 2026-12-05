# Bayesian block PDQ clustering

``` r

library(blockclusterPDQ)
set.seed(3)
mu <- rbind(c(-0.5, -2.5, 3), c(2.5, 0.5, -3), c(-3.5, 3.5, 0))
sim <- rblocknorm(100, 60, c(0.4, 0.4, 0.2), c(0.3, 0.3, 0.4),
  meanmat = mu, sigmamat = matrix(sqrt(2), 3, 3)
)
```

## The Gibbs posterior

`method = "BBPDQ"` replaces the likelihood with the exponential of a
loss (Bissiri et al. 2016). For block \\(k, l)\\ the loss is the
weighted Gaussian negative log-likelihood \\ \ell\_{kl} = \sum\_{ij}
w^{(kl)}\_{ij} \left\\\tfrac12\log\sigma^2\_{kl} + \tfrac12
(x\_{ij}-\mu\_{kl})^2/\sigma^2\_{kl}\right\\, \qquad w^{(kl)}\_{ij} =
\frac{p\_{ik}^2\\p\_{jl}^2}{q_k q_l}, \\ and the posterior is
proportional to the prior times \\\exp(-\lambda\_{kl}\ell\_{kl})\\. With
normal–inverse-gamma priors the block posteriors are conjugate.

Three settings make the posterior useful:

- **Learning rate.** The block weights of size-adjusted memberships sum
  to about one, so \\\lambda\_{kl} = 1\\ returns the prior. The default
  `lambda = "auto"` sets \\\lambda\_{kl} = N\_{kl}/W\_{kl}\\, where
  \\N\_{kl}\\ is the number of entries in the block and \\W\_{kl}\\ the
  sum of its weights. With hard memberships the Gibbs posterior then
  equals the conjugate posterior of the Gaussian latent block model
  given the partition.
- **Loss.** `loss = "likelihood"` keeps the log-variance term, without
  which the posterior of the block variances does not concentrate.
- **Sampler.** Memberships are functions of the block parameters, so
  they are not sampled. The default `sampler = "cut"` holds them at the
  BPDQ estimate (a cut posterior, Plummer 2015) and gives exact
  independent draws.

## Fitting

``` r

bfit <- BPDQ(sim$data, K = 3, L = 3, method = "BBPDQ",
  strategy = bpdq_strategy(nbtry = 1, nbxem = 3),
  bayes = bayes_control(n_iter = 1000, burnin = 200, nchains = 2)
)
bfit
#> Block PDQ clustering (BBPDQ, gaussianpd distance, classify): 100 x 60 data, K = 3, L = 3
#> Objective = 4.31878   JDF = 0.509973   iterations = 4   converged = TRUE
#> Row cluster counts:     20 46 34 
#> Column cluster counts:  26 15 19 
#> Block centers (data scale):
#>         [,1]    [,2]    [,3]
#> [1,]  0.0180 -3.5841  3.4524
#> [2,] -3.1242  2.4501  0.4929
#> [3,]  3.0469 -0.4376 -2.5381
#> BBPDQ (cut sampler): 800 kept draws per chain, 2 chain(s)
round(bfit$bayes$lambda, 1)
#>       [,1]  [,2]  [,3]
#> [1,] 600.7 456.3 513.5
#> [2,] 911.0 692.0 778.8
#> [3,] 783.2 594.9 669.5
```

## Posterior summaries

[`summary()`](https://rdrr.io/r/base/summary.html) reports, for every
block mean and variance, the posterior mean, standard deviation, 95%
credible interval, effective sample size and split \\\widehat R\\, on
the original data scale.

``` r

post <- summary(bfit)$posterior
post[, c("parameter", "mean", "q2.5", "q97.5", "ess", "rhat")]
#>      parameter        mean        q2.5      q97.5      ess      rhat
#> 1      mu[1,1]  0.01798604 -0.09893014  0.1260353 1544.004 0.9997035
#> 2  sigma2[1,1]  1.77562082  1.56885000  2.0095630 1600.000 1.0007169
#> 3      mu[1,2] -3.58411487 -3.74538970 -3.4227324 1586.491 1.0017157
#> 4  sigma2[1,2]  2.04881746  1.74790479  2.3949926 1315.780 0.9990371
#> 5      mu[1,3]  3.45242219  3.30193975  3.6015243 1277.316 1.0005629
#> 6  sigma2[1,3]  2.24419765  1.96737766  2.6109078 1600.000 0.9996843
#> 7      mu[2,1] -3.12419890 -3.20535411 -3.0424737 1495.300 0.9992279
#> 8  sigma2[2,1]  2.05201207  1.90584105  2.2215725 1370.450 1.0008371
#> 9      mu[2,2]  2.45010481  2.34293580  2.5556721 1561.085 1.0008743
#> 10 sigma2[2,2]  1.99505840  1.80255415  2.2191108 1481.095 1.0011266
#> 11     mu[2,3]  0.49294380  0.39847904  0.5869355 1517.042 0.9993306
#> 12 sigma2[2,3]  2.03960695  1.85820728  2.2460255 1550.380 1.0024568
#> 13     mu[3,1]  3.04685855  2.95220592  3.1385614 1595.016 0.9995376
#> 14 sigma2[3,1]  2.02371428  1.84191408  2.2252215 1600.000 1.0012615
#> 15     mu[3,2] -0.43755993 -0.55653332 -0.3192288 1600.000 0.9999522
#> 16 sigma2[3,2]  1.91399074  1.68033664  2.1752297 1600.000 1.0007048
#> 17     mu[3,3] -2.53812770 -2.64775173 -2.4259562 1600.000 1.0009804
#> 18 sigma2[3,3]  2.06702176  1.85280722  2.3056048 1479.815 1.0005942
```

## Diagnostics

``` r

plot(bfit, type = "trace")
```

![](bayesian_files/figure-html/unnamed-chunk-4-1.png)

With the default classification step every row and column here is
assigned with probability one. Under heavier overlap,
`plot(bfit, type = "uncertainty")` shows which rows and columns have a
maximum membership probability below one.

## The uncalibrated construction

For comparison, a unit learning rate without the log-variance term gives
a posterior that is essentially the prior. The chains still pass the
usual convergence checks, which only confirm that the sampler has
reached its target.

``` r

raw <- BPDQ(sim$data, K = 3, L = 3, method = "BBPDQ",
  strategy = bpdq_strategy(nbtry = 1, nbxem = 3),
  bayes = bayes_control(n_iter = 1000, burnin = 200, lambda = 1,
    loss = "distance"
  )
)
rp <- summary(raw)$posterior
head(rp[, c("parameter", "mean", "q2.5", "q97.5")])
#>     parameter       mean       q2.5      q97.5
#> 1     mu[1,1]  2.8616892 -0.2259845  6.2312720
#> 2 sigma2[1,1]  4.1441359  0.6527184 13.6391578
#> 3     mu[1,2] -2.4529714 -6.0094848  0.7119412
#> 4 sigma2[1,2]  2.9372047  0.5854568 11.0892657
#> 5     mu[1,3] -0.5025266 -4.2239141  3.1894443
#> 6 sigma2[1,3]  2.7961731  0.4941710 11.6622557
```

## References

Bissiri, Pier Giovanni, Chris C. Holmes, and Stephen G. Walker. 2016. “A
General Framework for Updating Belief Distributions.” *Journal of the
Royal Statistical Society: Series B (Statistical Methodology)* 78 (5):
1103–30. <https://doi.org/10.1111/rssb.12158>.

Plummer, Martyn. 2015. “Cuts in Bayesian Graphical Models.” *Statistics
and Computing* 25 (1): 37–43.
<https://doi.org/10.1007/s11222-014-9503-z>.
