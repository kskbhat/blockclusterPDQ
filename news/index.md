# Changelog

## blockclusterPDQ 0.1.0

- Initial CRAN submission.

### Block clustering

- [`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
  fits block probabilistic distance clustering (`pdtype = "pd"`) and its
  cluster-size adjusted version (`pdtype = "pdq"`) with squared
  Euclidean, Euclidean, squared Mahalanobis, Mahalanobis, Gaussian,
  Student-t and chi-square block distances.
- Memberships are hardened inside the iterations by default
  (`assign = "classify"`); membership probabilities are returned at the
  solution. `assign = "cluster"` keeps fuzzy memberships throughout.
- Block parameters are reported on the scale of the data
  (`params_original`).

### Estimation strategy

- [`bpdq_strategy()`](https://kskbhat.github.io/blockclusterPDQ/reference/bpdq_strategy.md)
  sets the initialization (`"emInit"`, `"cemInit"`, `"random"`,
  `"kmeans"`, `"pdq"`, `"input"`), the multi-start scheme (short runs, a
  long run from the best, repetitions) and the stopping rule
  (`"objective"`, `"jdf"`, `"parameter"`, `"membership"`, `"aitken"`).

### Bayesian block PDQ

- `method = "BBPDQ"` with
  [`bayes_control()`](https://kskbhat.github.io/blockclusterPDQ/reference/bayes_control.md)
  draws block means and variances from a Gibbs posterior with conjugate
  normal-inverse-gamma priors, a calibrated learning rate
  (`lambda = "auto"`) and a choice of samplers (`"cut"`,
  `"alternating"`, `"mh"`), with multiple chains, effective sample
  sizes, split R-hat and credible intervals.

### Tools

- [`cari()`](https://kskbhat.github.io/blockclusterPDQ/reference/cari.md)
  computes the co-clustering adjusted Rand index.
- [`rblocknorm()`](https://kskbhat.github.io/blockclusterPDQ/reference/rblocknorm.md)
  and
  [`rblockpois()`](https://kskbhat.github.io/blockclusterPDQ/reference/rblockpois.md)
  simulate Gaussian and Poisson block data.
- [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods, with
  plot types `"blockcluster"`, `"distribution"`, `"convergence"`,
  `"uncertainty"` and `"trace"`.
