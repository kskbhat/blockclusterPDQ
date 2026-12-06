# Case study: GDP growth of fifteen economies

This article clusters fifteen economies and the years 2000–2023 by their
annual growth rate of real GDP \[World Development Indicators, indicator
NY.GDP.MKTP.KD.ZG, World Bank (2024); licensed CC BY 4.0\]. Row clusters
group economies with similar growth paths; column clusters group years
in which the economies moved together.

``` r

library(blockclusterPDQ)
gdp <- read.csv("data/gdp_growth.csv", check.names = FALSE)
X <- as.matrix(gdp[, as.character(2000:2023)])
rownames(X) <- gdp$Country
dim(X)
#> [1] 15 24
range(X)
#> [1] -10.89448  14.23086
```

## Block PDQ with the Gaussian distance

``` r

set.seed(1)
fit <- BPDQ(X, K = 2, L = 3, blockdist = "gaussian")
split(rownames(X), fit$row_mem)
#> $`1`
#>  [1] "Argentina"          "Brazil"             "Germany"           
#>  [4] "United Kingdom"     "Japan"              "Korea, Rep."       
#>  [7] "Mexico"             "Russian Federation" "United States"     
#> [10] "South Africa"      
#> 
#> $`2`
#> [1] "China"     "Indonesia" "India"     "Turkiye"   "Viet Nam"
split(colnames(X), fit$col_mem)
#> $`1`
#> [1] "2000" "2003" "2004" "2005" "2006" "2007" "2010" "2011" "2021"
#> 
#> $`2`
#>  [1] "2001" "2002" "2008" "2012" "2013" "2014" "2015" "2016" "2017" "2018"
#> [11] "2019" "2022" "2023"
#> 
#> $`3`
#> [1] "2009" "2020"
```

``` r

plot(fit)
```

![](gdp-case-study_files/figure-html/unnamed-chunk-4-1.png)

The first row cluster holds the advanced and the other emerging
economies; the second holds four fast-growing Asian economies and
Türkiye. The column clusters are ordinary years, expansion and rebound
years, and the two global crisis years 2009 and 2020.

## Bayesian block PDQ

The Bayesian fit gives credible intervals for the mean growth and its
variance in each block.

``` r

set.seed(1)
bfit <- BBPDQ(X, K = 2, L = 3, ndraws = 5000)
post <- summary(bfit)$posterior
post[, c("parameter", "mean", "q2.5", "q97.5", "ess", "rhat")]
#>      parameter      mean       q2.5     q97.5       ess      rhat
#> 1      mu[1,1]  4.347401  3.8301596  4.866630 10000.000 0.9999376
#> 2  sigma2[1,1]  6.254020  4.7001332  8.329774  9706.794 0.9998685
#> 3      mu[1,2]  1.562817  1.1878968  1.934746  9888.017 0.9998134
#> 4  sigma2[1,2]  4.690749  3.6836056  5.982431  9069.718 0.9999403
#> 5      mu[1,3] -4.540911 -5.8435201 -3.191993  9916.665 0.9999760
#> 6  sigma2[1,3]  9.358432  5.2825284 16.529418 10000.000 1.0000753
#> 7      mu[2,1]  7.639040  6.9297331  8.322720 10000.000 0.9998915
#> 8  sigma2[2,1]  5.853106  3.8894265  8.731538  9631.390 0.9998653
#> 9      mu[2,2]  5.741312  5.2041139  6.288698 10000.000 1.0004534
#> 10 sigma2[2,2]  5.104670  3.6350083  7.137240  9591.094 1.0000308
#> 11     mu[2,3]  2.177056 -0.7701242  5.208316  9485.096 1.0000222
#> 12 sigma2[2,3] 23.030674 10.5693001 48.343586  9890.701 0.9998601
```

In the crisis years the first cluster contracted, while the mean growth
of the fast-growing cluster has a wide interval that includes zero and
the largest variance of all blocks: these economies reacted to the
crises very differently.

``` r

plot(bfit, type = "trace")
```

![](gdp-case-study_files/figure-html/unnamed-chunk-6-1.png)

The posterior membership probabilities show which assignments are firm.

``` r

row_p <- setNames(apply(bfit$row_prob, 1, max), rownames(X))
col_p <- setNames(apply(bfit$col_prob, 1, max), colnames(X))
round(head(sort(row_p), 4), 3)
#>     Turkiye Korea, Rep.   Indonesia   Argentina 
#>       0.847       0.980       1.000       1.000
round(head(sort(col_p), 4), 3)
#>  2003  2002  2011  2001 
#> 0.896 0.957 0.972 0.988
```

## References

World Bank. 2024. *World Development Indicators: GDP Growth (Annual %),
Indicator NY.GDP.MKTP.KD.ZG*.
[Https://databank.worldbank.org/source/world-development-indicators](https://databank.worldbank.org/source/world-development-indicators).
