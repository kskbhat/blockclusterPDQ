# Estimation strategy for BPDQ

Sets the initialization, multi-start and stopping parameters used by
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md).
The design follows the `xem`/`XEM` strategy of the blockcluster package
(Bhatia, Iovleff and Govaert, 2017): `nbxem` short runs (`xem`) from
different initializations, a long run (`XEM`) from the best short run,
and the whole procedure repeated `nbtry` times, keeping the best result.
Initializations that give an empty row or column cluster are discarded
and redrawn, up to `nbinitmax` times.

## Usage

``` r
bpdq_strategy(
  init = c("emInit", "cemInit", "random", "kmeans", "pdq", "input"),
  nbtry = 2,
  nbxem = 5,
  nbinit_iter = 10,
  eps_init = 0.01,
  nbiter_xem = 50,
  eps_xem = 1e-04,
  nbiter_XEM = 500,
  eps_XEM = 1e-06,
  nbinitmax = 20,
  stopcriteria = NULL,
  select = NULL,
  min_size = 0.25
)
```

## Arguments

- init:

  Initialization of the row and column memberships:

  `"emInit"`

  :   (default) a random k-means++ seeding (`K` rows and `L` columns
      drawn as spread-out prototypes, every row and column joining its
      nearest prototype) followed by `nbinit_iter` soft BPDQ sweeps,
      stopped early when the relative change of the block centers falls
      below `eps_init` (blockcluster's `emInitStep`).

  `"cemInit"`

  :   as `"emInit"` but with hard (classification) memberships during
      the initial sweeps (blockcluster's `cemInitStep`).

  `"random"`

  :   random fuzzy memberships only (blockcluster's `randomInit`).
      Rarely useful for PD-type updates, which cannot move away from the
      nearly equal block centers such memberships produce.

  `"kmeans"`

  :   k-means on the rows and on the columns.

  `"pdq"`

  :   one-way PDQ clustering of rows and of columns with FPDclustering,
      if installed.

  `"input"`

  :   user-supplied `row_mem` and `col_mem` in
      [`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md),
      for example the posterior memberships of a latent block model
      fitted with another package.

- nbtry:

  Number of tries of the whole xem/XEM strategy.

- nbxem:

  Number of short runs (initializations) per try.

- nbinit_iter:

  Maximum number of sweeps inside `"emInit"`/`"cemInit"`.

- eps_init:

  Tolerance of the initialization sweeps.

- nbiter_xem:

  Maximum iterations of each short run.

- eps_xem:

  Tolerance of each short run.

- nbiter_XEM:

  Maximum iterations of the long run.

- eps_XEM:

  Tolerance of the long run.

- nbinitmax:

  Maximum number of redraws when an initialization produces an empty row
  or column cluster.

- stopcriteria:

  Stopping rule: `"objective"` (relative change of the extremal
  function), `"jdf"` (relative change of the joint distance function),
  `"parameter"` (relative change of the block centers, as blockcluster's
  `"Parameter"`), `"membership"` (largest change of a membership
  probability) or `"aitken"` (Aitken-accelerated objective). `NULL`
  chooses from `method` in
  [`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md):
  `"jdf"` for `"PDBQJ"`, `"parameter"` for the t distance (whose degrees
  of freedom drift slowly, so the objective keeps changing after the
  partition and centers have settled) and `"objective"` otherwise.

- select:

  How the best run is chosen among starts: `"loglik"` (classification
  log-likelihood of the hard partition; robust to the variance inflation
  that can lower the extremal function of variance-based distances) or
  `"objective"` (smallest extremal function). `NULL` uses `"objective"`
  for `sqeuclidean`, `euclidean` and `chisquare` and `"loglik"`
  otherwise.

- min_size:

  Anti-collapse floor for PDQ cluster sizes, as a fraction of the equal
  size: each `q_k` is kept at least `min_size * n / K` (and each `q_l`
  at least `min_size * d / L`). `0` switches the floor off.

## Value

An object of class `bpdq_strategy`.

## Examples

``` r
bpdq_strategy()
#> BPDQ estimation strategy
#>   init          emInit
#>   nbtry         2
#>   nbxem         5
#>   nbinit_iter   10
#>   eps_init      0.01
#>   nbiter_xem    50
#>   eps_xem       1e-04
#>   nbiter_XEM    500
#>   eps_XEM       1e-06
#>   nbinitmax     20
#>   stopcriteria  (auto)
#>   select        (auto)
#>   min_size      0.25
bpdq_strategy(init = "kmeans", nbxem = 10, stopcriteria = "aitken")
#> BPDQ estimation strategy
#>   init          kmeans
#>   nbtry         2
#>   nbxem         10
#>   nbinit_iter   10
#>   eps_init      0.01
#>   nbiter_xem    50
#>   eps_xem       1e-04
#>   nbiter_XEM    500
#>   eps_XEM       1e-06
#>   nbinitmax     20
#>   stopcriteria  aitken
#>   select        (auto)
#>   min_size      0.25
```
