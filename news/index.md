# Changelog

## blockclusterPDQ 0.1.0

### Bug fixes

- Gaussian probabilistic distance now follows the paper (eq. 17):
  d_kl(x_ij) = (x_ij - mu_kl)^2 / (2 sigma2_kl), per block. The old code
  subtracted the largest log-density over all blocks, which made the
  distance relative across blocks.
- Student-t distance is now ((v+1)/2) log(1 + delta/v), per block, with
  the same fix as above.
- `tpd`: the degrees of freedom were returned as `NA` after the first
  update and never estimated; they are now estimated from the t-EM
  digamma equation (block weights p^2). The variance update used
  (v+1)/delta instead of (v+1)/(v+delta).
- `std = TRUE` standardized each column, which removes the
  column-cluster mean differences that define the column blocks.
  Standardization is now one global center and scale for the whole
  matrix; parameters are also reported on the original scale
  (`params_original`).
- Removed the O(n^2) centering matrix used for standardization.
- Removed unused helper files (`helpers.R`, `Rough.R`, `DFKM.R`); one
  helper had an inverted dimension test.
- The `"aitken"` convergence option was accepted but never used; it now
  works.
- `ordinal` and `nominal` were listed but not implemented; they now give
  a clear error.
- The package help page was copied from another package; rewritten.

### Algorithm and strategy

- The engine is vectorized (matrix products instead of four nested
  loops).
- New
  [`bpdq_strategy()`](https://kskbhat.github.io/blockclusterPDQ/reference/bpdq_strategy.md)
  following blockcluster’s xem/XEM strategy: `nbxem` short runs, a long
  run from the best, `nbtry` repetitions, redraws of initializations
  that give empty clusters (`nbinitmax`), and selection of the best run
  by classification log-likelihood or by the extremal function.
- Initializations `"emInit"` and `"cemInit"` (random seeding followed by
  soft or hard BPDQ sweeps), `"random"`, `"kmeans"`, `"pdq"`, `"input"`.
  `FPDclustering` is optional. The dependency on `blockcluster`, which
  is archived on CRAN, has been removed; memberships from a
  `blockcluster` fit can be supplied with `init = "input"`.
- Stopping rules `"objective"` and `"jdf"` (relative change),
  `"parameter"` (relative change of block centers), `"membership"`,
  `"aitken"`.
- Default `assign` is now `"classify"` (hard memberships inside the
  iterations, CEM-type); PD membership probabilities are still returned.
  Run to convergence, the fuzzy version (`assign = "cluster"`) is pulled
  towards a collapsed partition on wide matrices. New `gamma` argument
  (memberships proportional to (q/d)^gamma) and `min_size` floor for PDQ
  sizes, against block collapse with `assign = "cluster"`.

### Bayesian block PDQ

- New `method = "BBPDQ"` with
  [`bayes_control()`](https://kskbhat.github.io/blockclusterPDQ/reference/bayes_control.md):
  conjugate normal-inverse-gamma updates (paper eq. 31-38), learning
  rate fixed or calibrated per block (`lambda = "auto"`), loss
  `"likelihood"` or `"distance"`, samplers `"cut"`, `"alternating"`
  (Algorithm 1) and `"mh"`, multiple chains, effective sample size,
  split R-hat, credible intervals for parameters and memberships, and
  trace plots.

### Other

- New
  [`cari()`](https://kskbhat.github.io/blockclusterPDQ/reference/cari.md)
  (co-clustering adjusted Rand index),
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) and new plot types
  `"convergence"`, `"trace"`, `"uncertainty"`.
- [`rblocknorm()`](https://kskbhat.github.io/blockclusterPDQ/reference/rblocknorm.md)
  and
  [`rblockpois()`](https://kskbhat.github.io/blockclusterPDQ/reference/rblockpois.md)
  are vectorized.
- Unit tests (testthat).
