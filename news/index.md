# Changelog

## blockclusterPDQ 0.1.0

- Initial CRAN submission.

### Block clustering

- [`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
  clusters the rows and columns of a data matrix by block probabilistic
  distance clustering, with cluster sizes estimated
  (`size_adjust = TRUE`, BPDQ) or kept equal (`size_adjust = FALSE`,
  BPD).
- Six block distances: `"sqeuclidean"`, `"euclidean"`, `"mahalanobis"`,
  `"gaussian"`, `"t"` (with block-specific degrees of freedom) and
  `"binomial"` (binomial probabilistic distance for ordered categories,
  given as codes or as factors).
- Two membership rules: `rule = "pd"`, probability inversely
  proportional to a power `gamma` of the distance, and `rule = "exp"`,
  probability decaying exponentially with the distance, with cluster
  sizes estimated as proportions.
- Semi-supervised clustering: known row and column clusters
  (`row_labels`, `col_labels`) guide the starts and are used in every
  iteration, kept fixed or, with `trust` below 1, open to correction by
  the data.
  [`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
  uses them in every posterior assignment draw.
- Several starts (k-means++ or k-means), each run to a stable partition;
  the best is kept, by the extremal function or the classification
  log-likelihood depending on the distance. A starting partition can be
  supplied with `row_mem` and `col_mem`.
- Membership probabilities of every row and column, and block parameters
  on the scale of the data.

### Bayesian block PDQ clustering

- [`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
  draws the block means and variances of Gaussian blocks from a
  calibrated Gibbs posterior given the BPDQ partition. The draws are
  exact and independent. It reports posterior means, credible intervals,
  effective sample sizes, split R-hat and row and column assignment
  probabilities.

### Tools

- [`cari()`](https://kskbhat.github.io/blockclusterPDQ/reference/cari.md)
  computes the co-clustering adjusted Rand index.
- [`rblocknorm()`](https://kskbhat.github.io/blockclusterPDQ/reference/rblocknorm.md)
  and
  [`rblockbinom()`](https://kskbhat.github.io/blockclusterPDQ/reference/rblockbinom.md)
  simulate Gaussian and binomial block data.
- [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods, with
  plot types `"blocks"`, `"distribution"`, `"convergence"`,
  `"uncertainty"` and `"trace"`.
