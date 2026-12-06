# blockclusterPDQ <a href="https://kskbhat.github.io/blockclusterPDQ/"><img src="man/figures/logo.png" alt="blockclusterPDQ website" align="right" height="139"/></a>

<!-- badges: start -->
[![R-CMD-check](https://github.com/kskbhat/blockclusterPDQ/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/kskbhat/blockclusterPDQ/actions/workflows/R-CMD-check.yaml) [![pages-build-deployment](https://github.com/kskbhat/blockclusterPDQ/actions/workflows/pages/pages-build-deployment/badge.svg)](https://github.com/kskbhat/blockclusterPDQ/actions/workflows/pages/pages-build-deployment)
[![codecov](https://codecov.io/gh/kskbhat/blockclusterPDQ/branch/main/graph/badge.svg)](https://app.codecov.io/gh/kskbhat/blockclusterPDQ)
[![GitHub](https://img.shields.io/github/v/release/kskbhat/blockclusterPDQ?include_prereleases&label=GitHub%20Release)](https://github.com/kskbhat/blockclusterPDQ/releases)
<!--
[![CRAN Status](https://www.r-pkg.org/badges/version/blockclusterPDQ)](https://CRAN.R-project.org/package=blockclusterPDQ)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/blockclusterPDQ?color=blue)](https://r-pkg.org/pkg/blockclusterPDQ)[![CRAN monthly downloads](https://cranlogs.r-pkg.org/badges/last-month/blockclusterPDQ?color=green)](https://kskbhat.r-universe.dev/blockclusterPDQ)
[![DOI](https://img.shields.io/badge/DOI-10.32614%2FCRAN.package.blockclusterPDQ-blue.svg)](https://doi.org/10.32614/CRAN.package.blockclusterPDQ)
[![R-hub](https://github.com/kskbhat/blockclusterPDQ/actions/workflows/rhub.yaml/badge.svg)](https://github.com/kskbhat/blockclusterPDQ/actions/workflows/rhub.yaml)
-->
<!-- badges: end -->

An R package for block probabilistic distance clustering and its Bayesian extension.

Clusters the **rows and the columns** of a data matrix at the same time, so that the matrix is divided into homogeneous blocks. Implements block probabilistic distance (BPD) clustering and its cluster-size adjusted version (BPDQ) by [Bhat Kapu & Kiruthika (2025)](https://doi.org/10.21203/rs.3.rs-6973596/v1), which extend the probabilistic distance clustering of [Ben-Israel & Iyigun (2008)](https://doi.org/10.1007/s00357-008-9002-z) and [Iyigun & Ben-Israel (2008)](https://doi.org/10.1017/S0269964808000351) to two-way data, with the Gaussian and Student-t distances of [Tortora et al. (2020)](https://doi.org/10.1007/s42979-020-0067-z). A Bayesian version for Gaussian blocks uses a calibrated Gibbs posterior following [Bissiri, Holmes & Walker (2016)](https://doi.org/10.1111/rssb.12158) and a cut posterior ([Plummer, 2015](https://doi.org/10.1007/s11222-014-9503-z)). Rows and columns are assigned to their most probable cluster inside the iterations, as in the classification versions of the block EM algorithm of [Govaert & Nadif (2008)](https://doi.org/10.1016/j.csda.2007.09.007).

------------------------------------------------------------------------

## ✅ Why This Package?

-   **Two functions**: `BPDQ()` clusters the rows and columns; `BBPDQ()` adds posterior distributions of the block means and variances.
-   **Six block distances**: Squared Euclidean, Euclidean, Mahalanobis, Gaussian, Student-t and binomial, for continuous, heavy-tailed and ordered categorical data.
-   **Two membership rules**: the classical power rule (`rule = "pd"`) and an exponential rule (`rule = "exp"`) with cluster sizes estimated as proportions, which keeps overlapping or unequally spread blocks apart.
-   **Semi-supervised**: known row or column clusters (`row_labels`, `col_labels`) guide the starts and are used in every iteration, fixed or, with `trust` below 1, open to correction.
-   **Stable and fast**: Rows and columns are assigned to their most probable cluster inside the iterations, several starts are compared, and every computation works block by block, so large matrices fit in seconds.
-   **Uncertainty**: `BBPDQ()` gives posterior means, credible intervals and assignment probabilities from exact independent draws.
-   **Evaluation**: The co-clustering adjusted Rand index (`cari()`) and simulators for Gaussian and binomial block data (`rblocknorm()`, `rblockbinom()`).
-   **Visualization**: Plots of the reordered data, block distributions, convergence, membership uncertainty and posterior draws.

------------------------------------------------------------------------

## Installation

You can install the development version of `blockclusterPDQ` from GitHub using:

``` r
# Install devtools if needed
if (!requireNamespace("devtools", quietly = TRUE)) {
  install.packages("devtools")
}

# Install from GitHub
devtools::install_github("kskbhat/blockclusterPDQ", build_vignettes = TRUE)
```

------------------------------------------------------------------------

## Usage

``` r
library(blockclusterPDQ)
set.seed(1)
sim <- rblocknorm(100, 60, c(0.4, 0.6), c(0.3, 0.3, 0.4),
  meanmat = matrix(c(0, 3, -3, 0, 3, -3), nrow = 2)
)

# Block PDQ clustering with the Gaussian distance
fit <- BPDQ(sim$data, K = 2, L = 3, blockdist = "gaussian")
cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem)
plot(fit)

# Bayesian block PDQ clustering
bfit <- BBPDQ(sim$data, K = 2, L = 3)
summary(bfit)
plot(bfit)
```

The package has three vignettes:

- [Getting started](https://kskbhat.github.io/blockclusterPDQ/articles/blockclusterPDQ.html): `vignette("blockclusterPDQ")`
- [Block distances and fitting options](https://kskbhat.github.io/blockclusterPDQ/articles/distances.html): `vignette("distances", package = "blockclusterPDQ")`
- [Bayesian block PDQ clustering](https://kskbhat.github.io/blockclusterPDQ/articles/bayesian.html): `vignette("bayesian", package = "blockclusterPDQ")`

The [package website](https://kskbhat.github.io/blockclusterPDQ/) has two further articles:
a guide to [plotting fits](https://kskbhat.github.io/blockclusterPDQ/articles/plotting.html),
and a [case study](https://kskbhat.github.io/blockclusterPDQ/articles/gdp-case-study.html) clustering fifteen economies and 24 years by GDP growth.

------------------------------------------------------------------------

## Report a Bug or Request a Feature

If you encounter a bug or have an idea for a new feature in the **blockclusterPDQ** package, please let us know by opening an issue on GitHub:

- [Create an issue on GitHub](https://github.com/kskbhat/blockclusterPDQ/issues)
- For bugs: include a minimal reproducible example, describe the expected vs. actual behavior, and mention your R and package versions
- For feature requests: clearly describe the proposed feature, its purpose, and how it would benefit users

Your feedback and suggestions are valuable and help improve the package.
