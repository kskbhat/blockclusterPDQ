# blockclusterPDQ

An [R](https://www.r-project.org/) package for block probabilistic
distance clustering.

Clusters the **rows and the columns** of a data matrix simultaneously
into homogeneous blocks. Implements the Block Probabilistic Distance
(BPD) and Block PDQ (BPDQ) clustering algorithms proposed by [Bhat Kapu
& Kiruthika (2025)](https://doi.org/10.21203/rs.3.rs-6973596/v1), and
their Bayesian and exponential versions. The membership probabilities of
the rows and the columns are obtained from block distances and block
cluster sizes, so the algorithm can be used with both distances and
densities.

------------------------------------------------------------------------

## ✅ Why This Package?

- **Block clustering with distances**:
  [`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
  implements BPD and BPDQ clustering with Gaussian, *t*, squared
  Euclidean, squared Mahalanobis and binomial distances.
- **Uncertainty**:
  [`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
  performs Bayesian BPDQ clustering and gives credible intervals of the
  block means and variances, and assignment probabilities of the rows
  and the columns.
- **Overlapping blocks**: Block Cluster Collapse is corrected by hard
  memberships (`membership = "hard"`, default) and by the exponential
  rule (`rule = "exp"`), so the clusters are recovered even when the
  block variances are large.
- **Known clusters**: Known clusters of some rows or columns can be used
  in the clustering (`row_labels`, `col_labels`).
- **Evaluation**: Provides the co-clustering adjusted Rand index
  ([`cari()`](https://kskbhat.github.io/blockclusterPDQ/reference/cari.md))
  and the extended silhouette index
  ([`summary()`](https://rdrr.io/r/base/summary.html)).
- **Visualization**: Blockcluster plot, distribution plot, convergence
  plot and plots of the posterior draws.

------------------------------------------------------------------------

## Installation

You can install the development version of `blockclusterPDQ` from GitHub
using:

``` r

# Install devtools if needed
if (!requireNamespace("devtools", quietly = TRUE)) {
  install.packages("devtools")
}

# Install from GitHub
devtools::install_github("kskbhat/blockclusterPDQ")
```

------------------------------------------------------------------------

## Usage

``` r

library(blockclusterPDQ)
set.seed(1)
sim <- rblocknorm(100, 60, c(0.4, 0.6), c(0.3, 0.3, 0.4),
  meanmat = matrix(c(0, 3, -3, 0, 3, -3), nrow = 2)
)

# BPDQ clustering with the Gaussian distance
fit <- BPDQ(sim$data, K = 2, L = 3)
summary(fit)
plot(fit)
cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem)

# Bayesian BPDQ clustering
bfit <- BBPDQ(sim$data, K = 2, L = 3)
summary(bfit)
plot(bfit)
```

The package has three vignettes:

- [Getting
  started](https://kskbhat.github.io/blockclusterPDQ/articles/blockclusterPDQ.html):
  [`vignette("blockclusterPDQ")`](https://kskbhat.github.io/blockclusterPDQ/articles/blockclusterPDQ.md)
- [Block distances and
  options](https://kskbhat.github.io/blockclusterPDQ/articles/distances.html):
  [`vignette("distances", package = "blockclusterPDQ")`](https://kskbhat.github.io/blockclusterPDQ/articles/distances.md)
- [Bayesian BPDQ
  clustering](https://kskbhat.github.io/blockclusterPDQ/articles/bayesian.html):
  [`vignette("bayesian", package = "blockclusterPDQ")`](https://kskbhat.github.io/blockclusterPDQ/articles/bayesian.md)

The [package website](https://kskbhat.github.io/blockclusterPDQ/) has
further articles on [exponential BPDQ
clustering](https://kskbhat.github.io/blockclusterPDQ/articles/membership-rules.html),
[known row and column
clusters](https://kskbhat.github.io/blockclusterPDQ/articles/semi-supervised.html),
[plots](https://kskbhat.github.io/blockclusterPDQ/articles/plotting.html),
and [GDP growth of fifteen
economies](https://kskbhat.github.io/blockclusterPDQ/articles/gdp-case-study.html).

------------------------------------------------------------------------

## Citation

Bhat Kapu, S. and Kiruthika, C. (2025). Block Probabilistic Distance
Clustering: A Unified Framework and Evaluation. Research Square,
preprint. <https://doi.org/10.21203/rs.3.rs-6973596/v1>

------------------------------------------------------------------------

## Report a Bug or Request a Feature

If you encounter a bug or have an idea for a new feature in the
**blockclusterPDQ** package, please let us know by opening an issue on
GitHub:

- [Create an issue on
  GitHub](https://github.com/kskbhat/blockclusterPDQ/issues)
- For bugs: include a minimal reproducible example, describe the
  expected vs. actual behavior, and mention your R and package versions
- For feature requests: clearly describe the proposed feature, its
  purpose, and how it would benefit users

Your feedback and suggestions are valuable and help improve the package.
