# Changelog

## blockclusterPDQ 0.1.0

- Initial CRAN submission.
- [`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
  performs Block Probabilistic Distance (BPD) and Block PDQ (BPDQ)
  clustering of Bhat Kapu and Kiruthika (2025) with the Gaussian, *t*,
  squared Euclidean, squared Mahalanobis and binomial distances. Hard
  memberships (default) and an exponential membership rule correct Block
  Cluster Collapse. Fuzzy memberships are also available. Known row and
  column clusters can be given.
- [`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
  performs Bayesian BPDQ clustering for Gaussian blocks.
- [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods for
  both. The summary has the extended silhouette index and the total
  joint distance function (JDF).
- [`cari()`](https://kskbhat.github.io/blockclusterPDQ/reference/cari.md)
  calculates the co-clustering adjusted Rand index.
- [`rblocknorm()`](https://kskbhat.github.io/blockclusterPDQ/reference/rblocknorm.md)
  and
  [`rblockbinom()`](https://kskbhat.github.io/blockclusterPDQ/reference/rblockbinom.md)
  simulate Gaussian and binomial block data.
