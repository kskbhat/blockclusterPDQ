# blockclusterPDQ 0.1.0

* Initial CRAN submission.

## Block clustering

* `BPDQ()` fits block probabilistic distance clustering (`pdtype = "pd"`) and
  its cluster-size adjusted version (`pdtype = "pdq"`) with squared
  Euclidean, Euclidean, squared Mahalanobis, Mahalanobis, Gaussian,
  Student-t and chi-square block distances.
* Memberships are hardened inside the iterations by default
  (`assign = "classify"`); membership probabilities are returned at the
  solution. `assign = "cluster"` keeps fuzzy memberships throughout.
* Block parameters are reported on the scale of the data
  (`params_original`).

## Estimation strategy

* `bpdq_strategy()` sets the initialization (`"emInit"`, `"cemInit"`,
  `"random"`, `"kmeans"`, `"pdq"`, `"input"`), the multi-start scheme
  (short runs, a long run from the best, repetitions) and the stopping rule
  (`"objective"`, `"jdf"`, `"parameter"`, `"membership"`, `"aitken"`).

## Bayesian block PDQ

* `method = "BBPDQ"` with `bayes_control()` draws block means and variances
  from a Gibbs posterior with conjugate normal-inverse-gamma priors, a
  calibrated learning rate (`lambda = "auto"`) and a choice of samplers
  (`"cut"`, `"alternating"`, `"mh"`), with multiple chains, effective sample
  sizes, split R-hat and credible intervals.

## Tools

* `cari()` computes the co-clustering adjusted Rand index.
* `rblocknorm()` and `rblockpois()` simulate Gaussian and Poisson block data.
* `print()`, `summary()` and `plot()` methods, with plot types
  `"blockcluster"`, `"distribution"`, `"convergence"`, `"uncertainty"` and
  `"trace"`.
