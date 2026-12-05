# Block Probabilistic Distance Clustering

Simultaneous clustering of the rows and columns of a data matrix by
Block Probabilistic Distance (BPD) and Block PDQ clustering (Kapu and
Kiruthika, 2025), and its Gibbs-posterior Bayesian extension (BBPDQ).

## Usage

``` r
BPDQ(
  X,
  K,
  L,
  method = c("PDBQ", "PDBQJ", "BBPDQ"),
  blockdist = c("sqeuclidean", "euclidean", "sqmahalanobis", "mahalanobis", "gaussianpd",
    "tpd", "chisquare"),
  pdtype = c("pdq", "pd"),
  assign = c("classify", "cluster"),
  strategy = bpdq_strategy(),
  bayes = bayes_control(),
  std = TRUE,
  row_mem = NULL,
  col_mem = NULL,
  threshold = NULL,
  iter.max = NULL,
  convergeby = NULL,
  initialize = NULL,
  gamma = 1,
  verbose = FALSE
)
```

## Arguments

- X:

  Numeric data matrix, or an object coercible with
  [`as.matrix()`](https://rdrr.io/r/base/matrix.html).

- K:

  Number of row clusters (at least 2).

- L:

  Number of column clusters (at least 2).

- method:

  `"PDBQ"` (default; stops on the extremal function), `"PDBQJ"` (stops
  on the joint distance function) or `"BBPDQ"` (Bayesian block PDQ with
  Gaussian probabilistic distance; see
  [`bayes_control()`](https://kskbhat.github.io/blockclusterPDQ/reference/bayes_control.md)).

- blockdist:

  Block distance: `"sqeuclidean"` (default), `"euclidean"`,
  `"sqmahalanobis"`, `"mahalanobis"`, `"gaussianpd"` (Gaussian
  probabilistic distance), `"tpd"` (Student-t probabilistic distance,
  with block-specific degrees of freedom) or `"chisquare"` (non-negative
  count data). `method = "BBPDQ"` always uses `"gaussianpd"`.

- pdtype:

  `"pdq"` (default, cluster sizes estimated) or `"pd"` (all sizes equal
  to 1).

- assign:

  `"classify"` (default: hard memberships inside the iterations, a
  classification/CEM-type version of the algorithm) or `"cluster"`
  (fuzzy memberships throughout, as in the paper). With fuzzy
  memberships the extremal function tends to be minimized by a collapsed
  partition on wide matrices (see
  [blockclusterPDQ-package](https://kskbhat.github.io/blockclusterPDQ/reference/blockclusterPDQ-package.md));
  use `gamma > 1` with `"cluster"`. In both cases the returned
  `row_mem_prob` and `col_mem_prob` are PD membership probabilities.

- strategy:

  Initialization, multi-start and stopping settings; see
  [`bpdq_strategy()`](https://kskbhat.github.io/blockclusterPDQ/reference/bpdq_strategy.md).

- bayes:

  Settings for `method = "BBPDQ"`; see
  [`bayes_control()`](https://kskbhat.github.io/blockclusterPDQ/reference/bayes_control.md).

- std:

  Logical. If `TRUE` (default) continuous data are standardized by the
  overall mean and standard deviation of the matrix. A single global
  transformation keeps the block structure intact; column-wise
  standardization would remove the column-cluster mean differences.

- row_mem, col_mem:

  Starting row (n x K) and column (d x L) membership matrices, used when
  the initialization is `"input"`. Supplying them without changing the
  strategy switches the initialization to `"input"`.

- threshold, iter.max, convergeby, initialize:

  Deprecated shortcuts for `strategy$eps_XEM`, `strategy$nbiter_XEM`,
  `strategy$stopcriteria` (`"diff"` = `"objective"`, `"aitken"` =
  `"aitken"`) and `strategy$init`.

- gamma:

  Membership sharpening exponent: memberships are proportional to
  \\(q/d)^\gamma\\. `gamma = 1` (default) is the PD principle of the
  paper; values above 1 make memberships crisper (an anti-collapse
  device for `assign = "cluster"`, comparable to lowering the fuzzifier
  of fuzzy c-means).

- verbose:

  Print progress.

## Value

An object of class `"BPDQ"`, a list with

- data:

  The (standardized) data matrix used.

- K, L:

  Numbers of row and column clusters.

- row_mem, col_mem:

  Hard row and column labels.

- row_mem_prob, col_mem_prob:

  Row and column membership probabilities (posterior means for BBPDQ).

- row_dist, col_dist:

  Marginal row and column distances.

- rowclust_size, colclust_size:

  Row and column cluster sizes.

- params:

  Block parameters on the scale of `data` (`mu`, and `sigma2` / `v`
  where relevant).

- params_original:

  Block parameters on the original data scale.

- objective, jdf:

  Final extremal function and summed JDF.

- objective_trace:

  Extremal function at each iteration of the selected run.

- iterations, converged:

  Iterations used and convergence flag.

- score:

  Selection score of the chosen run.

- history:

  Objective and score of every short (xem) and long (XEM) run.

- bayes:

  For BBPDQ: draws (standardized scale), posterior summary with ESS and
  R-hat (`posterior`, standardized; `posterior_original`, data scale),
  membership credible intervals, learning rates and the acceptance rate.

- scaling:

  Center and scale used by `std`.

- call, settings:

  The call and the settings used.

## Details

The algorithm alternates between the row step (marginal row distances,
row sizes and row memberships; paper eq. 11a, 12b, 12a), the column step
(eq. 11b, 12d, 12c) and the block parameter step. It is run inside the
multi-start `xem`/`XEM` strategy of
[`bpdq_strategy()`](https://kskbhat.github.io/blockclusterPDQ/reference/bpdq_strategy.md).

## References

Kapu, S. B. and Kiruthika, C. (2025). Block probabilistic distance
clustering. Preprint.

Iyigun, C. and Ben-Israel, A. (2008). Probabilistic distance clustering
adjusted for cluster size. *Probability in the Engineering and
Informational Sciences*, 22(4), 603–621.

Tortora, C., McNicholas, P. D. and Palumbo, F. (2020). A probabilistic
distance clustering algorithm using Gaussian and Student-t multivariate
density distributions. *SN Computer Science*, 1, 65.

Bhatia, P. S., Iovleff, S. and Govaert, G. (2017). blockcluster: An R
package for model-based co-clustering. *Journal of Statistical
Software*, 76(9), 1–24.

## Examples

``` r
set.seed(1)
sim <- rblocknorm(60, 40, c(0.4, 0.6), c(0.3, 0.3, 0.4),
                  meanmat = matrix(c(0, 3, -3, 0, 3, -3), nrow = 2),
                  sigmamat = matrix(1, 2, 3))
fit <- BPDQ(sim$data, K = 2, L = 3, blockdist = "gaussianpd",
            strategy = bpdq_strategy(nbtry = 1, nbxem = 3))
fit
#> Block PDQ clustering (PDBQ, gaussianpd distance, classify): 60 x 40 data, K = 2, L = 3
#> Objective = 2.93488   JDF = 0.877808   iterations = 4   converged = TRUE
#> Row cluster counts:     35 25 
#> Column cluster counts:  15 16 9 
#> Block centers (data scale):
#>         [,1]    [,2]    [,3]
#> [1,]  2.9643 -2.9858  0.0901
#> [2,] -0.0538  2.9134 -2.9612
cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem)
#> [1] 1
# \donttest{
bfit <- BPDQ(sim$data, K = 2, L = 3, method = "BBPDQ",
             strategy = bpdq_strategy(nbtry = 1, nbxem = 3),
             bayes = bayes_control(n_iter = 600, burnin = 200))
summary(bfit)
#> BPDQ summary: method BBPDQ, distance gaussianpd, pdq, stop rule 'objective', selection 'loglik'
#> Objective 2.93563, JDF 0.878417, 4 iterations, converged: TRUE
#> 
#> Blocks (parameters on the original data scale):
#>  row_cluster col_cluster n_rows n_cols       mu sigma2
#>            1           1     35     16 -2.98183 1.1238
#>            2           1     25     16  2.91391 1.0082
#>            1           2     35      9  0.08848 1.0770
#>            2           2     25      9 -2.96308 0.9942
#>            1           3     35     15  2.96420 1.0798
#>            2           3     25     15 -0.05475 1.1117
#> 
#> Mean membership uncertainty (1 - max p): rows 0.000, columns 0.000
#> 
#> Posterior summary (original data scale):
#>    parameter     mean      sd     q2.5    q97.5   ess   rhat
#>      mu[1,1] -2.98183 0.04255 -3.06462 -2.90129 400.0 1.0020
#>  sigma2[1,1]  1.12378 0.06499  0.99247  1.24062 380.3 0.9984
#>      mu[1,2]  0.08848 0.05510 -0.01852  0.19744 400.0 1.0019
#>  sigma2[1,2]  1.07702 0.08947  0.92369  1.25839 400.0 0.9976
#>      mu[1,3]  2.96420 0.04463  2.87739  3.05386 400.0 0.9977
#>  sigma2[1,3]  1.07980 0.06571  0.95790  1.21257 303.5 0.9977
#>      mu[2,1]  2.91391 0.04660  2.81646  3.00214 400.0 0.9980
#>  sigma2[2,1]  1.00817 0.06922  0.87398  1.14528 400.0 1.0019
#>      mu[2,2] -2.96308 0.06694 -3.08752 -2.82703 400.0 1.0002
#>  sigma2[2,2]  0.99416 0.09418  0.82812  1.19218 380.0 0.9976
#>      mu[2,3] -0.05475 0.05483 -0.16740  0.05616 283.1 0.9999
#>  sigma2[2,3]  1.11175 0.08000  0.95782  1.28066 400.0 0.9999
#> Learning rate lambda_kl (standardized scale):
#>          [,1]     [,2]     [,3]
#> [1,] 478.5087 358.8815 463.3140
#> [2,] 404.4137 303.3102 391.5718
# }
```
