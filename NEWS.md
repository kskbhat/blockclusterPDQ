# blockclusterPDQ 0.1.0

* Initial CRAN submission.
* `BPDQ()` performs Block Probabilistic Distance (BPD) and Block PDQ (BPDQ)
  clustering of Bhat Kapu and Kiruthika (2025) with the Gaussian, *t*, squared
  Euclidean, squared Mahalanobis and binomial distances. Hard memberships
  (default) and an exponential membership rule correct Block Cluster Collapse.
  Fuzzy memberships are also available. Known row and column clusters can be
  given.
* `BBPDQ()` performs Bayesian BPDQ clustering for Gaussian blocks.
* `print()`, `summary()` and `plot()` methods for both. The summary has the
  extended silhouette index and the total joint distance function (JDF).
* `cari()` calculates the co-clustering adjusted Rand index.
* `rblocknorm()` and `rblockbinom()` simulate Gaussian and binomial block data.
