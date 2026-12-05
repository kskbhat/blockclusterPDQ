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
fit <- BPDQ(X, K = 2, L = 3, blockdist = "gaussianpd")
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
#>  [1] "2001" "2002" "2008" "2012" "2013" "2014" "2015" "2016" "2017" "2018"
#> [11] "2019" "2022" "2023"
#> 
#> $`2`
#> [1] "2009" "2020"
#> 
#> $`3`
#> [1] "2000" "2003" "2004" "2005" "2006" "2007" "2010" "2011" "2021"
```

``` r

plot(fit, type = "blockcluster")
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
bfit <- BPDQ(X, K = 2, L = 3, method = "BBPDQ",
  bayes = bayes_control(n_iter = 5000, burnin = 1000, nchains = 2)
)
post <- summary(bfit)$posterior
post[, c("parameter", "mean", "q2.5", "q97.5", "ess", "rhat")]
#>      parameter      mean       q2.5     q97.5      ess      rhat
#> 1      mu[1,1]  1.563263  1.1960035  1.927132 7644.183 1.0007410
#> 2  sigma2[1,1]  4.695854  3.6809597  5.967329 7608.377 0.9999034
#> 3      mu[1,2] -4.536449 -5.8855669 -3.194482 6882.843 1.0000742
#> 4  sigma2[1,2]  9.332592  5.1336143 16.596534 7521.360 0.9997800
#> 5      mu[1,3]  4.354192  3.8407814  4.868959 7498.990 1.0000670
#> 6  sigma2[1,3]  6.246966  4.6638080  8.377388 6486.832 0.9999059
#> 7      mu[2,1]  5.731589  5.1888097  6.276994 7519.176 1.0000822
#> 8  sigma2[2,1]  5.077936  3.6203812  7.134396 8000.000 1.0003996
#> 9      mu[2,2]  2.171156 -0.8397963  5.165385 7362.971 0.9999450
#> 10 sigma2[2,2] 22.951771 10.6053135 48.721124 8000.000 0.9999170
#> 11     mu[2,3]  7.625753  6.9129624  8.324483 7709.955 0.9999894
#> 12 sigma2[2,3]  5.872154  3.9362730  8.797482 7814.341 0.9999552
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

row_p <- setNames(apply(bfit$row_mem_prob, 1, max), rownames(X))
col_p <- setNames(apply(bfit$col_mem_prob, 1, max), colnames(X))
round(head(sort(row_p), 4), 3)
#>     Turkiye Korea, Rep.   Indonesia       India 
#>       0.948       0.987       0.996       0.998
round(head(sort(col_p), 4), 3)
#>  2003  2002  2011  2022 
#> 0.974 0.987 0.988 0.988
```

## References

World Bank. 2024. *World Development Indicators: GDP Growth (Annual %),
Indicator NY.GDP.MKTP.KD.ZG*.
[Https://databank.worldbank.org/source/world-development-indicators](https://databank.worldbank.org/source/world-development-indicators).
