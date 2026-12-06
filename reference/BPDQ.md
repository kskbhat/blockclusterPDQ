# Block probabilistic distance clustering

Clusters the rows and the columns of a data matrix at the same time by
block probabilistic distance (BPD) clustering or its cluster-size
adjusted version (BPDQ).

## Usage

``` r
BPDQ(
  X,
  K,
  L,
  blockdist = c("sqeuclidean", "euclidean", "mahalanobis", "gaussian", "t", "binomial"),
  size_adjust = TRUE,
  init = c("kmeanspp", "kmeans"),
  rule = c("pd", "exp"),
  gamma = 1,
  nstart = 10,
  maxit = 200,
  tol = 1e-06,
  std = TRUE,
  row_mem = NULL,
  col_mem = NULL,
  row_labels = NULL,
  col_labels = NULL,
  trust = 1,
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

- blockdist:

  Block distance between an entry \\x\\ and a block with center \\\mu\\
  (and scale \\\sigma\\, degrees of freedom \\\nu\\):

  `"sqeuclidean"`

  :   \\(x-\mu)^2\\ (default).

  `"euclidean"`

  :   \\\|x-\mu\|\\; the center is the block median.

  `"mahalanobis"`

  :   \\\|x-\mu\|/\sigma\\.

  `"gaussian"`

  :   \\(x-\mu)^2/(2\sigma^2)\\, the Gaussian probabilistic distance of
      Tortora et al. (2020).

  `"t"`

  :   \\\frac{\nu+1}{2}\log\\1+(x-\mu)^2/(\nu\sigma^2)\\\\, the
      Student-t probabilistic distance, with block-specific \\\nu\\; for
      heavy-tailed data.

  `"binomial"`

  :   the binomial probabilistic distance \\-\log P(x-1)\\, with \\x - 1
      \sim \mathrm{Binomial}(m-1, \pi)\\ in the block. For ordered
      categories with one peak per block.

  For `"binomial"`, `X` holds category codes \\1, \ldots, m\\, or
  factors (all columns share the same levels; ordered factors keep their
  order). The number of categories \\m\\ is the largest code. This
  distance is bounded, and the size update of BPDQ can then let one
  cluster absorb the others; when the size update empties a cluster, the
  equal-size (BPD) solution of that start is kept, and the result
  reports `size_adjust = FALSE`.

- size_adjust:

  Logical. `TRUE` (default) estimates the row and column cluster sizes
  (BPDQ); `FALSE` keeps them equal (BPD).

- init:

  Starting partitions: `"kmeanspp"` (default; k-means++ seeding of the
  rows and of the columns) or `"kmeans"` (k-means on the rows and on the
  columns). Ignored when `row_mem` and `col_mem` are given.

- rule:

  Membership rule: `"pd"` (default; probability inversely proportional
  to a power of the distance) or `"exp"` (probability decaying
  exponentially with the distance). See *Membership rules*.

- gamma:

  Positive exponent (`"pd"`) or rate (`"exp"`) of the membership rule.
  Default 1. Under `"pd"` with equal sizes it changes the probabilities
  but not the partition.

- nstart:

  Number of starts.

- maxit:

  Maximum number of iterations of each start.

- tol:

  Relative tolerance on the change of the block centers.

- std:

  Logical. If `TRUE` (default), continuous data are centered and scaled
  by the overall mean and standard deviation of the matrix before
  fitting; the block parameters are reported on the original scale. One
  global transformation keeps the block structure intact. Not used with
  `"binomial"`.

- row_mem, col_mem:

  Optional starting row and column partitions, as label vectors or as
  membership matrices (one row per object). Both must be given together;
  a single start is then run from them.

- row_labels, col_labels:

  Optional known row and column clusters for semi-supervised clustering:
  whole numbers from 1 to `K` (or `L`), or a factor, with `NA` for
  unknown. See *Semi-supervised clustering*.

- trust:

  Reliability of the known labels, between 0 and 1. `1` (default) fixes
  them; smaller values let the data overrule them.

- verbose:

  Logical; report the progress of each start.

## Value

An object of class `"BPDQ"`, a list with

- data:

  The data matrix.

- K, L:

  Numbers of row and column clusters.

- blockdist, size_adjust, rule, gamma:

  The settings used.

- row_labels, col_labels, trust:

  The known labels and their trust (`NULL` when none were given).

- row_mem, col_mem:

  Row and column cluster labels.

- row_prob, col_prob:

  Row (n x K) and column (d x L) membership probabilities.

- row_size, col_size:

  Row and column cluster sizes.

- params:

  Block parameters on the data scale: `mu`, and `sigma2` and `df` where
  the distance has them (K x L matrices). For `"binomial"`, `mu` is the
  block mean code, `prob` the binomial probabilities and `levels` the
  category labels.

- objective, objective_trace:

  Extremal function at the solution and at every iteration of the
  selected start.

- iterations, converged:

  Iterations of the selected start and whether it converged.

- scores:

  Selection score of every start.

- scaling:

  Center and scale used by `std`.

- call:

  The call.

## Details

In probabilistic distance clustering the probability that an object
belongs to a cluster is inversely proportional to its distance from the
cluster (Ben-Israel and Iyigun, 2008), scaled by the cluster size in the
PDQ version (Iyigun and Ben-Israel, 2008). The block version measures
the distance of a row to a row cluster through all the blocks of that
row cluster, and likewise for columns. The algorithm alternates three
steps until the partition no longer changes:

1.  row step: marginal row distances, row cluster sizes and row
    assignments;

2.  column step: the same for the columns;

3.  block step: the block parameters that minimize the within-block
    distances.

Rows and columns are assigned to their most probable cluster inside the
iterations. The membership probabilities of every row and column are
returned at the solution. Several starts are run and the best one is
kept: by the smallest extremal function for the `"sqeuclidean"` and
`"euclidean"` distances and for `rule = "exp"`, by the binomial
classification log-likelihood for `"binomial"`, and by the
classification log-likelihood of a Gaussian block model otherwise.

## Membership rules

Two rules link the membership probability \\p\_{ik}\\ of row \\i\\ in
row cluster \\k\\ to its marginal distance \\d\_{ik}\\ and the cluster
size \\q_k\\ (and likewise for columns):

- `rule = "pd"`:

  \\p\_{ik} \propto q_k / d\_{ik}^{\gamma}\\, the power principle \\p\\
  d^{\gamma}/q = \\ constant of Iyigun (2008, Sec. 3.2.8); \\\gamma =
  1\\ is PD clustering. The sizes are \\q_k \propto (\sum\_{i \in k}
  d\_{ik}^{\gamma})^{1/2}\\.

- `rule = "exp"`:

  \\p\_{ik} \propto q_k \exp(-\gamma d\_{ik})\\, the exponential
  principle of Iyigun (2008, Sec. 3.3) with cluster sizes. It follows
  from minimizing \\\sum\_{ik} p\_{ik} d\_{ik} + \sum\_{ik} p\_{ik}
  \log(p\_{ik}/q_k)\\ subject to \\\sum_k q_k = 1\\, which gives \\q_k =
  \sum_i p\_{ik}/n\\, the proportion of rows in cluster \\k\\. The
  distances of `"gaussian"`, `"t"` and `"mahalanobis"` then include the
  normalizing term of their density (Gaussian, Student-t and Laplace),
  so that \\d\\ is a negative log-density.

With hard memberships and the `"pd"` size update, the extremal function
at the optimal sizes is \\(\sum_k S_k^{1/2})^2/n\\, where \\S_k\\ is the
distance sum of cluster \\k\\; merging two clusters lowers it whenever
it less than doubles their distance sum, so overlapping clusters tend to
merge. A larger \\\gamma\\ sharpens the distance ratios and resists
this. The `"exp"` rule has no such tendency, and is the safer choice for
overlapping blocks, blocks with different spreads, and categorical data.

## Semi-supervised clustering

When some row or column clusters are known, give them in `row_labels`
and `col_labels` (cluster numbers, `NA` for unknown). The labels are
used throughout the fit:

- starts: the first start groups the labeled side by its labels and the
  other side by its profile over those groups, the second joins
  unlabeled objects to the nearest labeled group, and random starts are
  renumbered to agree with the labels before they are fixed;

- iterations: a labeled object with label indicator \\r\\ has membership
  \\\theta r + (1-\theta) p\\, where \\p\\ is its unsupervised
  membership and \\\theta\\ = `trust`; this minimizes \\(1-\theta)\sum_k
  d_k p_k^2 + \theta \sum_k d_k (p_k-r_k)^2\\ (Iyigun, 2008, Ch. 10);

- results: the returned memberships and probabilities include the
  labels.

With `trust = 1` (default) the labels are fixed, as in the
semi-supervised latent block models of the blockcluster package; with
`trust < 1` the data can overrule a label.

## References

Ben-Israel, A. and Iyigun, C. (2008). Probabilistic D-clustering.
*Journal of Classification*, 25(1), 5–26.

Iyigun, C. (2008). *Probabilistic Distance Clustering*. PhD thesis,
Rutgers, The State University of New Jersey.
[doi:10.7282/T3JW8F81](https://doi.org/10.7282/T3JW8F81)

Iyigun, C. and Ben-Israel, A. (2008). Probabilistic distance clustering
adjusted for cluster size. *Probability in the Engineering and
Informational Sciences*, 22(4), 603–621.

Tortora, C., McNicholas, P. D. and Palumbo, F. (2020). A probabilistic
distance clustering algorithm using Gaussian and Student-t multivariate
density distributions. *SN Computer Science*, 1, 65.

## See also

[`summary.BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/summary.BPDQ.md)
and
[`plot.BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/plot.BPDQ.md)
for summaries and plots,
[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
for the Bayesian version,
[`cari()`](https://kskbhat.github.io/blockclusterPDQ/reference/cari.md)
to compare partitions.

## Examples

``` r
set.seed(1)
sim <- rblocknorm(60, 40, c(0.4, 0.6), c(0.3, 0.3, 0.4),
  meanmat = matrix(c(0, 3, -3, 0, 3, -3), nrow = 2)
)
fit <- BPDQ(sim$data, K = 2, L = 3, blockdist = "gaussian")
fit
#> Block PDQ clustering, gaussian distance: 60 x 40 data, K = 2, L = 3
#> Objective 2.93488 after 3 iterations (converged)
#> Row cluster counts:    35 25 
#> Column cluster counts: 16 15 9 
#> Block centers:
#>         [,1]    [,2]    [,3]
#> [1,] -2.9858  2.9643  0.0901
#> [2,]  2.9134 -0.0538 -2.9612
cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem)
#> [1] 1
```
