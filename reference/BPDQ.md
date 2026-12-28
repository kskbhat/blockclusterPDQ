# Block PDQ clustering

Performs Block Probabilistic Distance (BPD) clustering and Block
Probabilistic Distance clustering adjusted for block cluster size (BPDQ)
of Bhat Kapu and Kiruthika (2025). The rows and the columns of a data
matrix are clustered simultaneously.

## Usage

``` r
BPDQ(
  X,
  K,
  L,
  blockdist = c("gaussian", "t", "sqeuclidean", "sqmahalanobis", "binomial"),
  size_adjust = TRUE,
  membership = c("hard", "fuzzy"),
  rule = c("pd", "exp"),
  gamma = 1,
  init = c("pdq", "kmeanspp", "kmeans"),
  nstart = 10,
  maxit = 200,
  tol = NULL,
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

  A numeric data matrix, or an object that can be converted to one. For
  `"binomial"`, the category codes \\1, \ldots, m\\ or factors with
  common levels.

- K, L:

  Numbers of row clusters and column clusters (at least 2).

- blockdist:

  Block distance: `"gaussian"` (default), `"t"`, `"sqeuclidean"`,
  `"sqmahalanobis"` or `"binomial"`. See *Block distances*.

- size_adjust:

  Logical. If `TRUE` (default) the cluster sizes are estimated (BPDQ).
  If `FALSE` they are kept equal (BPD).

- membership:

  `"hard"` (default) assigns every row and column to its most probable
  cluster inside the iterations, which avoids Block Cluster Collapse.
  `"fuzzy"` uses the membership probabilities. See *Block Cluster
  Collapse*.

- rule:

  Membership rule, `"pd"` (default) or `"exp"`. See *Membership rules*.

- gamma:

  A positive number, the exponent (`"pd"`) or the rate (`"exp"`) of the
  membership rule. Default is 1.

- init:

  Method for the starting partitions, applied to the rows and to the
  columns separately: `"pdq"` (default, one-way PDQ clustering),
  `"kmeanspp"` (k-means++ seeding) or `"kmeans"`. With fuzzy memberships
  the partition is first improved by the algorithm with hard
  memberships.

- nstart:

  Number of starts. The start with the largest classification
  log-likelihood (smallest extremal function for `rule = "exp"`) is
  returned.

- maxit:

  Maximum number of iterations.

- tol:

  The iterations stop when the extremal function changes by less than
  `tol`. With hard memberships the partition should also remain the
  same. By default 0.5 for `rule = "pd"` with fuzzy memberships, and
  0.001 otherwise.

- std:

  Logical. If `TRUE` (default) the data are centered and scaled by the
  overall mean and standard deviation of the matrix. The block
  parameters are returned on the original scale. Not used for
  `"binomial"`.

- row_mem, col_mem:

  Optional starting partitions of the rows and the columns, as label
  vectors or membership matrices. Both should be given together, and the
  algorithm is then run once from them.

- row_labels, col_labels:

  Optional known clusters of the rows and the columns: whole numbers or
  a factor, with `NA` for unknown. See *Known clusters*.

- trust:

  A number between 0 and 1, the reliability of the known clusters.
  Default is 1.

- verbose:

  Logical. If `TRUE` the progress of each start is reported.

## Value

An object of class `"BPDQ"`, which is a list with the following
components:

- data:

  The data matrix.

- K, L:

  Numbers of row and column clusters.

- blockdist, size_adjust, membership, rule, gamma:

  The settings used.

- row_mem, col_mem:

  Row and column clusters.

- row_prob, col_prob:

  Membership probabilities of the rows (\\n \times K\\) and of the
  columns (\\d \times L\\).

- row_dist, col_dist:

  Marginal distances of the rows (\\n \times K\\) and of the columns
  (\\d \times L\\).

- row_size, col_size:

  Row and column cluster sizes. They are proportions for `rule = "exp"`.

- params:

  Block parameters as \\K \times L\\ matrices: `mu`, and where
  applicable `sigma2`, `df` and `prob`. For `"binomial"`, `levels` has
  the categories.

- objective, objective_trace:

  Extremal function at the solution and at every iteration.

- jdf:

  Total JDF, \\\sum\_{i,j} D(x\_{ij})\\, where \\D(x\_{ij})\\ is
  averaged over the blocks. `NA` for `rule = "exp"`.

- iterations, converged:

  Number of iterations and whether the algorithm converged.

- collapsed:

  `TRUE` in the case of Block Cluster Collapse.

- scores:

  Score of every start that did not collapse.

- row_labels, col_labels, trust:

  The known clusters and their reliability.

- scaling:

  Center and scale used by `std`.

- call:

  The call.

## BPDQ clustering

Let \\X = \[x\_{ij}\]\\ be an \\n \times d\\ data matrix whose rows are
grouped into \\K\\ row clusters and whose columns are grouped into \\L\\
column clusters. The PDQ block clustering principle states that, for a
given entry \\x\_{ij}\\, \$\$\frac{p\_{kl}(x\_{ij})\\
d\_{kl}(x\_{ij})}{q\_{kl}} = D(x\_{ij})\$\$ is the same constant for
every block cluster \\(k, l)\\. Here \\p\_{kl}(x\_{ij})\\ is the
membership probability, \\d\_{kl}(x\_{ij})\\ is the block distance,
\\q\_{kl} = q\_{k\cdot} q\_{\cdot l}\\ is the block cluster size and
\\D(x\_{ij})\\ is the joint distance function (JDF). The row and column
clusters are independent, so that \\p\_{kl}(x\_{ij}) \approx
p\_{k\cdot}(x\_{i\cdot})\\ p\_{\cdot l}(x\_{\cdot j})\\, and the
extremal function \$\$F = \sum\_{i,j,k,l}
\frac{p\_{k\cdot}(x\_{i\cdot})^2\\ p\_{\cdot l}(x\_{\cdot j})^2\\
d\_{kl}(x\_{ij})}{q\_{k\cdot}\\ q\_{\cdot l}}\$\$ is minimized by
alternating between the rows and the columns.

Given the column memberships, the marginal row distances, the row
cluster sizes and the row membership probabilities are
\$\$d\_{k\cdot}(x\_{i\cdot}) = \sum\_{j,l} \frac{p\_{\cdot l}(x\_{\cdot
j})^2}{q\_{\cdot l}}\\ d\_{kl}(x\_{ij}),\$\$ \$\$q\_{k\cdot} = n\\
\frac{\\\sum_i p\_{k\cdot}(x\_{i\cdot})^2\\
d\_{k\cdot}(x\_{i\cdot})\\^{1/2}}{\sum_a \\\sum_i
p\_{a\cdot}(x\_{i\cdot})^2\\ d\_{a\cdot}(x\_{i\cdot})\\^{1/2}}, \qquad
p\_{k\cdot}(x\_{i\cdot}) = \frac{q\_{k\cdot} /
d\_{k\cdot}(x\_{i\cdot})}{\sum_a q\_{a\cdot} /
d\_{a\cdot}(x\_{i\cdot})}.\$\$ The columns are updated in the same way,
and then the block parameters. The steps are repeated until the extremal
function changes by less than `tol`. With `size_adjust = FALSE` all the
cluster sizes are equal to one, which gives BPD clustering.

## Block distances

- `"gaussian"`, `"t"`, `"binomial"`:

  The probabilistic distance \$\$d\_{kl}(x\_{ij}) = \ln
  \frac{M(x\_{ij})}{f(x\_{ij}; \theta\_{kl})},\$\$ where \\f(\cdot;
  \theta\_{kl})\\ is the density of block \\(k, l)\\ and \\M(x\_{ij})\\
  is the maximum of \\f(x\_{ij}; \theta\_{kl})\\ over all the blocks.
  The density is Gaussian with mean \\\mu\_{kl}\\ and variance
  \\\sigma^2\_{kl}\\, location-scale \\t\\ with \\v\_{kl}\\ degrees of
  freedom, or binomial. A block with a large variance has a small
  density everywhere and therefore a large distance.

- `"sqeuclidean"`:

  The squared Euclidean distance \\(x\_{ij} - \mu\_{kl})^2\\.

- `"sqmahalanobis"`:

  The squared Mahalanobis distance \\(x\_{ij} - \mu\_{kl})^2 /
  \sigma^2\_{kl}\\. It is, up to a factor of two, the Gaussian
  probabilistic distance with \\M\\ taken as the maximum of the density
  of block \\(k, l)\\ alone.

The parameters \\\mu\_{kl}\\ and \\\sigma^2\_{kl}\\ are the mean and the
variance of the data with weights \\p\_{k\cdot}(x\_{i\cdot})^2\\
p\_{\cdot l}(x\_{\cdot j})^2\\. For the \\t\\ distance these weights are
multiplied by \\(v\_{kl} + 1)/(v\_{kl} + \delta\_{kl})\\, with
\\\delta\_{kl} = (x\_{ij} - \mu\_{kl})^2 / \sigma^2\_{kl}\\, and
\\v\_{kl}\\ solves a digamma equation.

The Gaussian distance is recommended for general use and the \\t\\
distance for data with outliers. The binomial distance is meant for
ordered categories \\1, \ldots, m\\, with \\x\_{ij} - 1\\ binomial with
\\m - 1\\ trials.

## Block Cluster Collapse

When the blocks overlap, the algorithm with fuzzy memberships can
converge to fewer clusters than requested, or to clusters with the same
block centers. This is called Block Cluster Collapse. It affects the
squared Euclidean and squared Mahalanobis distances more than the
probabilistic distances. The package has two corrections:

- `membership = "hard"` (default). Every row and column is assigned to
  its most probable cluster inside the iterations, and the membership
  probabilities are calculated at the solution. The algorithm is run
  first with equal sizes and then with the size update. If the size
  update empties a cluster, the equal-size solution is kept and the
  result has `size_adjust = FALSE`.

- `rule = "exp"`, the exponential rule given below, with hard or fuzzy
  memberships. It is suitable when the block variances are very large.

`membership = "fuzzy"` with `rule = "pd"` is the algorithm as given in
Bhat Kapu and Kiruthika (2025). It starts from the partition obtained
with hard memberships, and it should be used when the blocks are well
separated. A small `tol` then allows more iterations towards the
collapsed solution, and for this reason its default is not very small.

A start that collapses is discarded and drawn again. A warning is given
when every start collapses.

## Membership rules

- `rule = "pd"`:

  \\p\_{k\cdot} \propto q\_{k\cdot} / d\_{k\cdot}^{\gamma}\\. With
  \\\gamma = 1\\ this is the BPDQ principle given above. In the size
  update \\d\_{k\cdot}\\ is replaced by \\d\_{k\cdot}^{\gamma}\\.

- `rule = "exp"`:

  Exponential BPDQ clustering, \\p\_{k\cdot} \propto q\_{k\cdot}
  \exp(-\gamma\\ d\_{k\cdot})\\, where the cluster size \\q\_{k\cdot}\\
  is the mean membership probability of the cluster and the marginal
  distance is \\\sum\_{j,l} p\_{\cdot l}(x\_{\cdot j})\\
  d\_{kl}(x\_{ij})\\. The function minimized is \\\gamma \sum
  p\_{k\cdot} p\_{\cdot l} d\_{kl} + \sum p\_{k\cdot} \ln(p\_{k\cdot} /
  q\_{k\cdot}) + \sum p\_{\cdot l} \ln(p\_{\cdot l} / q\_{\cdot l})\\.
  The block parameters have the weights \\p\_{k\cdot} p\_{\cdot l}\\,
  and \\M(x\_{ij})\\ cancels from the memberships.

## Known clusters

The known clusters of some rows or columns can be given in `row_labels`
and `col_labels`. For a row with known cluster \\r\\ the membership
probability is \\t\\ 1(k = r) + (1 - t)\\ p\_{k\cdot}(x\_{i\cdot})\\,
where \\t\\ is `trust`. With `trust = 1` the known clusters are fixed,
and with `trust < 1` the data can change them. The known clusters are
also used to form the starting partitions.

## References

Bhat Kapu, S. and Kiruthika, C. (2025). Block Probabilistic Distance
Clustering: A Unified Framework and Evaluation. Research Square,
preprint.
[doi:10.21203/rs.3.rs-6973596/v1](https://doi.org/10.21203/rs.3.rs-6973596/v1)

## See also

[`summary.BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/summary.BPDQ.md)
and
[`plot.BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/plot.BPDQ.md)
for the results,
[`BBPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BBPDQ.md)
for Bayesian BPDQ clustering,
[`cari()`](https://kskbhat.github.io/blockclusterPDQ/reference/cari.md)
to compare two block clusterings.

## Examples

``` r
set.seed(1)
sim <- rblocknorm(60, 40, c(0.4, 0.6), c(0.3, 0.3, 0.4),
  meanmat = matrix(c(0, 3, -3, 0, 3, -3), nrow = 2)
)

# Gaussian BPDQ clustering
fit <- BPDQ(sim$data, K = 2, L = 3)
fit
#> Block PDQ (BPDQ) clustering, gaussian distance, hard memberships
#> Data: 60 rows, 40 columns; K = 2, L = 3
#> Extremal function: 0.888063 after 2 iterations (converged)
#> Rows in each row cluster:        35 25 
#> Columns in each column cluster:  15 16 9 
#> Block means:
#>          col 1  col 2    col 3
#> row 1  2.96433 -2.986  0.09013
#> row 2 -0.05384  2.913 -2.96121
cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem)
#> [1] 1

# Squared Euclidean BPD clustering
BPDQ(sim$data, K = 2, L = 3, blockdist = "sqeuclidean", size_adjust = FALSE)
#> Block PD (BPD) clustering, sqeuclidean distance, hard memberships
#> Data: 60 rows, 40 columns; K = 2, L = 3
#> Extremal function: 353.866 after 1 iterations (converged)
#> Rows in each row cluster:        25 35 
#> Columns in each column cluster:  9 16 15 
#> Block means:
#>          col 1  col 2    col 3
#> row 1 -2.96121  2.913 -0.05384
#> row 2  0.09013 -2.986  2.96433

# Exponential BPDQ clustering
BPDQ(sim$data, K = 2, L = 3, rule = "exp")
#> Exponential Block PDQ (BPDQ) clustering, gaussian distance, hard memberships
#> Data: 60 rows, 40 columns; K = 2, L = 3
#> Extremal function: 1190.65 after 1 iterations (converged)
#> Rows in each row cluster:        25 35 
#> Columns in each column cluster:  15 9 16 
#> Block means:
#>          col 1    col 2  col 3
#> row 1 -0.05384 -2.96121  2.913
#> row 2  2.96433  0.09013 -2.986

# Fuzzy memberships
BPDQ(sim$data, K = 2, L = 3, membership = "fuzzy")
#> Block PDQ (BPDQ) clustering, gaussian distance, fuzzy memberships
#> Data: 60 rows, 40 columns; K = 2, L = 3
#> Extremal function: 0.815753 after 1 iterations (converged)
#> Rows in each row cluster:        25 35 
#> Columns in each column cluster:  15 9 16 
#> Block means:
#>          col 1    col 2  col 3
#> row 1 -0.05737 -2.96003  2.912
#> row 2  2.95707  0.09482 -2.984
```
