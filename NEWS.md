# blockclusterPDQ 0.1.0

* Initial CRAN submission.

## Block clustering

* `BPDQ()` clusters the rows and columns of a data matrix by block
  probabilistic distance clustering, with cluster sizes estimated
  (`size_adjust = TRUE`, BPDQ) or kept equal (`size_adjust = FALSE`, BPD).
* Nine block distances: `"sqeuclidean"`, `"euclidean"`, `"mahalanobis"`,
  `"gaussian"`, `"t"` (with block-specific degrees of freedom),
  `"chisquare"` (for counts), and for categorical data `"nominal"`
  (matching distance), `"ordinal"` (cumulative distance) and `"binomial"`
  (binomial probabilistic distance). Categorical data can be given as codes
  or as factors.
* Several starts (k-means++ or k-means), each run to a stable partition; the
  best is kept, by the extremal function or the classification
  log-likelihood depending on the distance. A starting partition can be
  supplied with `row_mem` and `col_mem`.
* Membership probabilities of every row and column, and block parameters on
  the scale of the data.

## Simulation

* `rblocknorm()`, `rblockpois()`, `rblockcat()` and `rblockbinom()` simulate
  Gaussian, Poisson, categorical and binomial block data.

## Bayesian block PDQ clustering

* `BBPDQ()` draws the block means and variances of Gaussian blocks from a
  calibrated Gibbs posterior given the BPDQ partition. The draws are exact and
  independent. It reports posterior means, credible intervals, effective
  sample sizes, split R-hat and row and column assignment probabilities.

## Tools

* `cari()` computes the co-clustering adjusted Rand index.
* `rblocknorm()` and `rblockpois()` simulate Gaussian and Poisson block data.
* `print()`, `summary()` and `plot()` methods, with plot types `"blocks"`,
  `"distribution"`, `"convergence"`, `"uncertainty"` and `"trace"`.
