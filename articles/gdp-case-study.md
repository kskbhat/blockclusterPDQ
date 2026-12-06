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
#> 1      mu[1,1]  4.347459  3.8287815  4.865964 10000.000 0.9998883
#> 2  sigma2[1,1]  6.255270  4.7001332  8.330575  9688.042 0.9998580
#> 3      mu[1,2]  1.563080  1.1890094  1.937666  9911.945 0.9998277
#> 4  sigma2[1,2]  4.689154  3.6836056  5.982431  7768.842 0.9998792
#> 5      mu[1,3] -4.543570 -5.8580788 -3.182992  9939.533 0.9999534
#> 6  sigma2[1,3]  9.362693  5.2825284 16.525768 10000.000 1.0001010
#> 7      mu[2,1]  7.639106  6.9271702  8.335965 10000.000 0.9999004
#> 8  sigma2[2,1]  5.852825  3.8893958  8.721407  9612.136 0.9998896
#> 9      mu[2,2]  5.741407  5.2022503  6.288164 10000.000 1.0004232
#> 10 sigma2[2,2]  5.105620  3.6352935  7.146901  9671.297 0.9999819
#> 11     mu[2,3]  2.175744 -0.7948552  5.158150  9599.599 1.0000699
#> 12 sigma2[2,3] 23.038172 10.5693001 48.446361  9868.898 0.9998496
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
#>     Turkiye Korea, Rep.   Argentina      Brazil 
#>       0.849       0.978       1.000       1.000
round(head(sort(col_p), 4), 3)
#>  2003  2002  2011  2001 
#> 0.896 0.956 0.974 0.989
```

## References

World Bank. 2024. *World Development Indicators: GDP Growth (Annual %),
Indicator NY.GDP.MKTP.KD.ZG*.
[Https://databank.worldbank.org/source/world-development-indicators](https://databank.worldbank.org/source/world-development-indicators).
