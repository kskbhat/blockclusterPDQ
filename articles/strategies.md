# Distances, initialization and stopping rules

``` r

library(blockclusterPDQ)
set.seed(11)
mu <- rbind(c(-0.5, -2.5, 3), c(2.5, 0.5, -3), c(-3.5, 3.5, 0))
sim <- rblocknorm(100, 60, c(0.4, 0.4, 0.2), c(0.3, 0.3, 0.4),
  meanmat = mu, sigmamat = matrix(sqrt(3), 3, 3)
)
```

## Block distances

The block distance \\d\_{kl}(x\_{ij})\\ measures how far an entry is
from block \\(k, l)\\. Row and column memberships are inversely
proportional to the marginal distances, and the algorithm minimizes the
extremal principle \\\sum\_{ijkl} p\_{ik}^2 p\_{jl}^2 d\_{kl}(x\_{ij}) /
(q_k q_l)\\.

| `blockdist` | Distance | Data |
|----|----|----|
| `"sqeuclidean"` | squared Euclidean | continuous |
| `"euclidean"` | Euclidean | continuous |
| `"sqmahalanobis"` | squared distance scaled by block variance | continuous |
| `"mahalanobis"` | distance scaled by block standard deviation | continuous |
| `"gaussianpd"` | Gaussian probabilistic distance (Tortora et al. 2020) | continuous |
| `"tpd"` | Student-t probabilistic distance (Tortora et al. 2020) | heavy tails |
| `"chisquare"` | chi-square distance | counts |

The Gaussian probabilistic distance is half the squared Mahalanobis
distance, so the two give the same partition.

``` r

dists <- c("sqeuclidean", "sqmahalanobis", "gaussianpd", "tpd")
sapply(dists, function(b) {
  f <- BPDQ(sim$data, K = 3, L = 3, blockdist = b,
    strategy = bpdq_strategy(nbtry = 1, nbxem = 3)
  )
  cari(sim$rowclass, sim$colclass, f$row_mem, f$col_mem)
})
#>   sqeuclidean sqmahalanobis    gaussianpd           tpd 
#>             1             1             1             1
```

`pdtype = "pd"` fixes all cluster sizes at one (BPD); the default
`pdtype = "pdq"` estimates them (BPDQ). Under heavy overlap BPD is more
reliable, because the size update of BPDQ favors larger clusters.

## Classification step and block cluster collapse

With fuzzy memberships throughout (`assign = "cluster"`, the original
algorithm), the configuration in which every block has the same center
is a fixed point of the updates, and on wide matrices with overlapping
blocks the algorithm drifts towards it. The default
`assign = "classify"` hardens the memberships inside the iterations, in
the spirit of the classification EM algorithm, and compares random
starts by the classification log-likelihood.

``` r

truth <- list(pr = diag(3)[sim$rowclass, ], pc = diag(3)[sim$colclass, ])
fuzzy <- suppressWarnings(BPDQ(sim$data, K = 3, L = 3, blockdist = "gaussianpd",
  assign = "cluster", row_mem = truth$pr, col_mem = truth$pc
))
hard <- BPDQ(sim$data, K = 3, L = 3, blockdist = "gaussianpd",
  strategy = bpdq_strategy(nbtry = 1, nbxem = 3)
)
c(
  fuzzy = cari(sim$rowclass, sim$colclass, fuzzy$row_mem, fuzzy$col_mem),
  classify = cari(sim$rowclass, sim$colclass, hard$row_mem, hard$col_mem)
)
#>    fuzzy classify 
#>        0        1
table(fuzzy$row_mem)
#> 
#>   2 
#> 100
```

Even when started from the true partition, the fuzzy algorithm ends with
a single row cluster (and a warning, suppressed here), while the
classification version recovers the blocks.

## Initialization

`bpdq_strategy(init = )` follows the initializations of the
`blockcluster` package (Bhatia et al. 2017):

- `"emInit"` (default): random seeding followed by a few soft sweeps;
- `"cemInit"`: random seeding followed by a few hard sweeps;
- `"kmeans"`: k-means on the rows and on the columns;
- `"random"`: random fuzzy memberships;
- `"pdq"`: one-way PDQ clustering with the `FPDclustering` package, if
  installed;
- `"input"`: user-supplied `row_mem` and `col_mem`, for example
  memberships from another co-clustering method.

The multi-start strategy runs `nbxem` short runs of at most `nbiter_xem`
iterations, continues the best one for at most `nbiter_XEM` iterations,
and repeats this `nbtry` times.

``` r

bpdq_strategy(init = "kmeans", nbxem = 10, nbtry = 1)
#> BPDQ estimation strategy
#>   init          kmeans
#>   nbtry         1
#>   nbxem         10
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
```

## Stopping rules

`stopcriteria` chooses when an iteration stops: the relative change of
the extremal principle (`"objective"`), of the joint distance function
(`"jdf"`), of the block parameters (`"parameter"`), of the memberships
(`"membership"`), or an Aitken extrapolation of the objective
(`"aitken"`).

``` r

fit <- BPDQ(sim$data, K = 3, L = 3, blockdist = "sqeuclidean",
  strategy = bpdq_strategy(init = "cemInit", nbtry = 1, nbxem = 3,
    stopcriteria = "aitken"
  )
)
fit$iterations
#> [1] 6
plot(fit, type = "convergence")
```

![](strategies_files/figure-html/unnamed-chunk-5-1.png)

## References

Bhatia, Parmeet Singh, Serge Iovleff, and Gérard Govaert. 2017.
“Blockcluster: An R Package for Model-Based Co-Clustering.” *Journal of
Statistical Software* 76 (9): 1–24.
<https://doi.org/10.18637/jss.v076.i09>.

Tortora, Cristina, Paul D. McNicholas, and Francesco Palumbo. 2020. “A
Probabilistic Distance Clustering Algorithm Using Gaussian and Student-t
Multivariate Density Distributions.” *SN Computer Science* 1: 65.
<https://doi.org/10.1007/s42979-020-0067-z>.
