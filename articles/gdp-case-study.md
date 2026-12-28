# GDP growth of fifteen economies

``` r

library(blockclusterPDQ)
```

The data have the annual GDP growth rates of fifteen economies from 2000
to 2023 (World Bank 2025). The rows are the economies and the columns
are the years. A row cluster has economies with similar growth, and a
column cluster has years with similar growth.

``` r

gdp <- read.csv("data/gdp_growth.csv", check.names = FALSE)
X <- as.matrix(gdp[, as.character(2000:2023)])
rownames(X) <- gdp$Country
dim(X)
#> [1] 15 24
```

## BPDQ clustering

The data matrix is small, and the solution from ten starts can depend on
the seed. Therefore 100 starts are used.

``` r

set.seed(1)
fit <- BPDQ(X, K = 2, L = 3, nstart = 100)
fit
#> Block PDQ (BPDQ) clustering, gaussian distance, hard memberships
#> Data: 15 rows, 24 columns; K = 2, L = 3
#> Extremal function: 2.28109 after 3 iterations (converged)
#> Rows in each row cluster:        9 6 
#> Columns in each column cluster:  7 15 2 
#> Block means:
#>       col 1 col 2   col 3
#> row 1 7.161 4.181 -0.4448
#> row 2 3.516 1.645 -5.1245
split(rownames(X), fit$row_mem)
#> $`1`
#> [1] "Argentina"          "Brazil"             "China"             
#> [4] "Indonesia"          "India"              "Korea, Rep."       
#> [7] "Russian Federation" "Turkiye"            "Viet Nam"          
#> 
#> $`2`
#> [1] "Germany"        "United Kingdom" "Japan"          "Mexico"        
#> [5] "United States"  "South Africa"
split(colnames(X), fit$col_mem)
#> $`1`
#> [1] "2000" "2004" "2005" "2006" "2007" "2010" "2021"
#> 
#> $`2`
#>  [1] "2001" "2002" "2003" "2008" "2011" "2012" "2013" "2014" "2015" "2016"
#> [11] "2017" "2018" "2019" "2022" "2023"
#> 
#> $`3`
#> [1] "2009" "2020"
```

``` r

plot(fit)
```

![](gdp-case-study_files/figure-html/unnamed-chunk-4-1.png)

One of the column clusters has the years 2009 and 2020, which are the
years of the global financial crisis and the COVID-19 pandemic.

``` r

plot(fit, type = "distribution")
```

![](gdp-case-study_files/figure-html/unnamed-chunk-5-1.png)

## Bayesian BPDQ clustering

[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
gives the credible intervals of the mean growth and its variance in
every block.

``` r

set.seed(1)
bfit <- BBPDQ(X, K = 2, L = 3, ndraws = 5000, nstart = 100)
split(rownames(X), bfit$row_mem)
#> $`1`
#> [1] "Argentina"          "Brazil"             "China"             
#> [4] "Indonesia"          "India"              "Korea, Rep."       
#> [7] "Russian Federation" "Turkiye"            "Viet Nam"          
#> 
#> $`2`
#> [1] "Germany"        "United Kingdom" "Japan"          "Mexico"        
#> [5] "United States"  "South Africa"
split(colnames(X), bfit$col_mem)
#> $`1`
#> [1] "2000" "2004" "2005" "2006" "2007" "2010" "2021"
#> 
#> $`2`
#>  [1] "2001" "2002" "2003" "2008" "2011" "2012" "2013" "2014" "2015" "2016"
#> [11] "2017" "2018" "2019" "2022" "2023"
#> 
#> $`3`
#> [1] "2009" "2020"
print(bfit$posterior, digits = 3)
#>      parameter   mean    sd  q2.5 q97.5   ess rhat
#> 1      mu[1,1]  7.152 0.324  6.52  7.79 10000    1
#> 2  sigma2[1,1]  6.608 1.183  4.71  9.29  9654    1
#> 3      mu[1,2]  4.181 0.292  3.60  4.75  9957    1
#> 4  sigma2[1,2] 11.503 1.416  9.07 14.63  7779    1
#> 5      mu[1,3] -0.447 1.213 -2.81  1.99 10000    1
#> 6  sigma2[1,3] 27.219 9.004 14.96 49.23 10000    1
#> 7      mu[2,1]  3.522 0.240  3.05  3.98 10000    1
#> 8  sigma2[2,1]  2.431 0.531  1.60  3.67 10000    1
#> 9      mu[2,2]  1.648 0.124  1.41  1.89 10000    1
#> 10 sigma2[2,2]  1.426 0.212  1.06  1.90  9770    1
#> 11     mu[2,3] -5.084 0.701 -6.49 -3.65  9568    1
#> 12 sigma2[2,3]  6.108 2.438  2.94 12.32  9836    1
```

``` r

plot(bfit)
```

![](gdp-case-study_files/figure-html/unnamed-chunk-7-1.png)

The assignment probabilities show the economies and the years whose
clusters are less certain.

``` r

row_p <- apply(bfit$row_prob, 1, max)
col_p <- apply(bfit$col_prob, 1, max)
round(head(sort(row_p), 4), 3)
#> United Kingdom   South Africa      Argentina         Brazil 
#>          0.852          0.998          1.000          1.000
round(head(sort(col_p), 4), 3)
#>  2005  2007  2004  2000 
#> 0.737 0.930 0.998 1.000
```

## References

World Bank. 2025. *World Development Indicators: GDP Growth (Annual %),
Indicator NY.GDP.MKTP.KD.ZG*.
<https://data.worldbank.org/indicator/NY.GDP.MKTP.KD.ZG>.
