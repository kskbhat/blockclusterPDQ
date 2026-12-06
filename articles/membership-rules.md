# Membership rules: power and exponential

``` r

library(blockclusterPDQ)
```

[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
assigns every row and column to a cluster through a *membership rule*: a
relation between the probability \\p\_{ik}\\ that row \\i\\ belongs to
row cluster \\k\\, its distance \\d\_{ik}\\ to that cluster and the
cluster size \\q_k\\. The argument `rule` chooses between two rules, and
`gamma` sets their strength. This article derives both rules, explains
why the classical rule can merge clusters when the cluster sizes are
estimated, and compares the two on simulated data.

Throughout, \\d\_{ik}\\ is the *marginal* distance of row \\i\\ to row
cluster \\k\\: the sum of the block distances of the entries of row
\\i\\ over the blocks of row cluster \\k\\. Columns are treated the same
way with the roles of rows and columns exchanged.

## The power rule (`rule = "pd"`)

Probabilistic distance clustering (Ben-Israel and Iyigun, 2008) rests on
one principle: the probability of membership is inversely proportional
to the distance. Adjusted for cluster size (Iyigun and Ben-Israel,
2008), the principle is \\ \frac{p\_{ik}\\ d\_{ik}}{q_k} = D_i, \qquad
\text{a constant for each row } i. \\ Iyigun (2008, Sec. 3.2.8) allows a
power of the distance, \\p\_{ik}\\ d\_{ik}^{\gamma} / q_k = D_i\\.
Solving for \\p\_{ik}\\ and using \\\sum_k p\_{ik} = 1\\:

1.  \\p\_{ik} = D_i\\ q_k / d\_{ik}^{\gamma}\\.
2.  Summing over \\k\\: \\1 = D_i \sum_m q_m / d\_{im}^{\gamma}\\, so
    \\D_i = \left(\sum_m q_m / d\_{im}^{\gamma}\right)^{-1}\\.
3.  Hence \\ p\_{ik} = \frac{q_k / d\_{ik}^{\gamma}}{\sum_m q_m /
    d\_{im}^{\gamma}} . \\

With \\\gamma = 1\\ this is PD clustering. A larger \\\gamma\\ sharpens
the memberships; as \\\gamma \to \infty\\ every row goes to its nearest
cluster with probability one.

### Where the cluster sizes come from

The principle is the stationarity condition of the extremal problem \\
\min\_{p, q} \\ F = \sum_i \sum_k \frac{d\_{ik}^{\gamma}\\
p\_{ik}^2}{q_k} \quad \text{subject to} \quad \sum_k p\_{ik} = 1, \\
\sum_k q_k = n . \\ For fixed \\p\\, the Lagrangian in \\q\\ is \\\sum_k
S_k / q_k + \lambda (\sum_k q_k - n)\\ with \\S_k = \sum_i
d\_{ik}^{\gamma} p\_{ik}^2\\:

1.  \\\partial / \partial q_k\\: \\-S_k / q_k^2 + \lambda = 0\\, so
    \\q_k = \sqrt{S_k / \lambda}\\.
2.  \\\sum_k q_k = n\\ gives \\\sqrt{1/\lambda} = n / \sum_m
    \sqrt{S_m}\\.
3.  Hence \\q_k = n \sqrt{S_k} / \sum_m \sqrt{S_m}\\, equation (4.14) of
    Iyigun (2008).

## Why the size update can merge clusters

Inside the iterations
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
assigns every row to its most probable cluster, so \\p\_{ik}\\ is 0 or 1
and \\S_k = \sum\_{i \in k} d\_{ik}^{\gamma}\\ is the distance sum of
cluster \\k\\. Substitute the optimal sizes into \\F\\:

1.  \\F = \sum_k S_k / q_k = \sum_k S_k \sum_m \sqrt{S_m} / (n
    \sqrt{S_k})\\.
2.  \\F = \frac{1}{n} \left(\sum_k \sqrt{S_k}\right)^2\\.

Now merge clusters \\a\\ and \\b\\ into one cluster with distance sum
\\S\_{ab}\\. Only two terms of the sum change, so the merge lowers \\F\\
exactly when \\ \sqrt{S\_{ab}} \< \sqrt{S_a} + \sqrt{S_b} \iff S\_{ab}
\< S_a + S_b + 2\sqrt{S_a S_b} . \\ For two clusters of equal spread
(\\S_a = S_b = S\\) the condition is \\S\_{ab} \< 4 S\\: the
size-adjusted objective prefers the merged partition whenever merging
*less than doubles* the distance sum of the pair. Compare k-means, whose
objective is \\\sum_k S_k\\: merging never lowers it, since \\S\_{ab}
\ge S_a + S_b\\.

So when blocks overlap, the size-adjusted objective prefers fewer,
larger clusters. The two-stage fit of
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
(equal sizes first, then the size update) usually stays at the separated
solution, but it can drift towards the merged one. When the size update
empties a cluster, the fit keeps the equal-size solution of that start
and reports `size_adjust = FALSE`.

The objective can be checked directly on simulated data with overlapping
blocks: merge two true row clusters and compare \\F\\.

``` r

F_star <- function(X, z, w, K, L) {
  rows <- blockclusterPDQ:::.groups(z, K)
  cols <- blockclusterPDQ:::.groups(w, L)
  th <- blockclusterPDQ:::.start_params(X, rows, cols, "sqeuclidean", 1e-8)
  th <- blockclusterPDQ:::.update_params(X, rows, cols, th, "sqeuclidean", 1e-8)
  dr <- blockclusterPDQ:::.row_dist(X, cols, rep(1, L), th, "sqeuclidean")
  S <- vapply(seq_len(K), function(k) sum(dr[z == k, k]), numeric(1))
  sum(sqrt(S))^2 / nrow(X)
}
set.seed(4)
ov <- rblocknorm(150, 40, c(0.3, 0.3, 0.4), c(0.5, 0.5),
  meanmat = matrix(c(0, 1, 2, 2, 0, 1), 3)
)
merged <- ifelse(ov$rowclass == 3, 2L, ov$rowclass)
c(
  true_partition = F_star(ov$data, ov$rowclass, ov$colclass, 3, 2),
  clusters_2_and_3_merged = F_star(ov$data, merged, ov$colclass, 3, 2)
)
#>          true_partition clusters_2_and_3_merged 
#>               117.74771                88.16311
```

The merged partition has the smaller objective although it is wrong.

## The exponential rule (`rule = "exp"`)

Iyigun (2008, Sec. 3.3) gives a second principle in which the
probability decays exponentially with the distance, \\p\_{ik}\\
e^{d\_{ik}} = E_i\\, and derives it from an extremal problem smoothed by
an entropy term (his equation 3.46). Adding cluster sizes to that
problem gives the rule used by `rule = "exp"`: \\ \min\_{p, q} \\ \sum_i
\sum_k p\_{ik}\\ \gamma d\_{ik} + \sum_i \sum_k p\_{ik} \log
\frac{p\_{ik}}{q_k} \quad \text{subject to} \quad \sum_k p\_{ik} = 1, \\
\sum_k q_k = 1 . \\

*Memberships.* The Lagrangian for row \\i\\ is \\\sum_k p\_{ik}(\gamma
d\_{ik} + \log p\_{ik} - \log q_k) - \lambda_i(\sum_k p\_{ik} - 1)\\.

1.  \\\partial / \partial p\_{ik}\\: \\\gamma d\_{ik} + \log p\_{ik} +
    1 - \log q_k - \lambda_i = 0\\.
2.  So \\p\_{ik} = q_k\\ e^{-\gamma d\_{ik}}\\ e^{\lambda_i - 1}\\.
3.  Normalizing, \\ p\_{ik} = \frac{q_k\\ e^{-\gamma d\_{ik}}}{\sum_m
    q_m\\ e^{-\gamma d\_{im}}} . \\

*Sizes.* The terms in \\q\\ are \\-\sum_i \sum_k p\_{ik} \log q_k +
\mu(\sum_k q_k - 1)\\.

1.  \\\partial / \partial q_k\\: \\-\sum_i p\_{ik} / q_k + \mu = 0\\, so
    \\q_k = \sum_i p\_{ik} / \mu\\.
2.  \\\sum_k q_k = 1\\ gives \\\mu = n\\, so \\q_k = \sum_i p\_{ik} /
    n\\: the share of rows in cluster \\k\\.

The size of a cluster is now its share of the rows, not its spread, so a
dispersed cluster gains nothing. With hard memberships the objective is
\\\gamma \sum_k S_k - \sum_k n_k \log(n_k / n)\\; merging two clusters
raises the first term by \\\gamma(S\_{ab} - S_a - S_b) \ge 0\\ and
lowers the second by at most \\n \log 2\\, and the first term grows with
the number of columns. A merge therefore only pays when the clusters are
nearly identical.

### Distances as negative log-densities

When \\d\\ is a negative log-density and \\\gamma = 1\\, the objective
above is the negative classification log-likelihood of a latent block
model, and
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
with `rule = "exp"` is the classification EM algorithm of Govaert and
Nadif (2008). For this reason, under `rule = "exp"` the `"gaussian"`,
`"t"` and `"mahalanobis"` distances include the normalizing term of
their density:

| `blockdist`     | distance under `rule = "exp"`                           |
|-----------------|---------------------------------------------------------|
| `"gaussian"`    | \\\tfrac12 \log(2\pi\sigma^2) + (x-\mu)^2/(2\sigma^2)\\ |
| `"t"`           | \\-\log t\_\nu(x; \mu, \sigma^2)\\                      |
| `"mahalanobis"` | \\\log(2\sigma) + \lvert x-\mu\rvert/\sigma\\ (Laplace) |
| `"binomial"`    | \\-\log P(x-1)\\, already a log-probability             |

Without the normalizing term the Gaussian objective would not depend on
the partition at all: with \\\sigma^2\_{kl}\\ estimated from its block,
\\\sum (x-\mu)^2 / \sigma^2\\ equals the number of entries in the block.
The `"sqeuclidean"` and `"euclidean"` distances have no block scale; for
them `gamma` acts as an inverse temperature.

## Comparison on simulated data

Three settings with three row and two column clusters of unequal sizes.
In each, both rules estimate the cluster sizes (`size_adjust = TRUE`,
the default). The table reports the mean co-clustering adjusted Rand
index (CARI) over six data sets and how many fits kept the size update.

``` r

settings <- list(
  separated = list(mu = c(0, 3, 6, 6, 0, 3), sd = NULL),
  overlapping = list(mu = c(0, 1, 2, 2, 0, 1), sd = NULL),
  unequal_spread = list(mu = c(0, 1, 2, 2, 0, 1), sd = c(0.5, 1, 2, 2, 0.5, 1))
)
compare <- function(st, rule) {
  r <- vapply(1:6, function(s) {
    set.seed(s)
    sdm <- if (is.null(st$sd)) NULL else matrix(st$sd, 3)
    sim <- rblocknorm(150, 40, c(0.2, 0.3, 0.5), c(0.3, 0.7),
      meanmat = matrix(st$mu, 3), sigmamat = sdm
    )
    fit <- suppressWarnings(BPDQ(sim$data, 3, 2, blockdist = "gaussian",
                                 rule = rule, nstart = 5))
    c(cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem), fit$size_adjust)
  }, numeric(2))
  c(cari = mean(r[1, ]), size_update_kept = sum(r[2, ]))
}
res <- t(sapply(settings, function(st) c(pd = compare(st, "pd"), exp = compare(st, "exp"))))
round(res, 2)
#>                pd.cari pd.size_update_kept exp.cari exp.size_update_kept
#> separated         1.00                   6        1                    6
#> overlapping       0.99                   3        1                    6
#> unequal_spread    0.52                   2        1                    6
```

The two rules agree when the blocks are well separated. With overlapping
or unequally spread blocks, the power rule loses the size update in some
fits and falls back to equal sizes, and with unequal spreads its
partition is poor; the exponential rule keeps the size update and
recovers the blocks.

## The effect of `gamma`

`gamma` changes how sharply the memberships respond to the distances.
Under `rule = "pd"` with equal sizes, every row still goes to its
nearest cluster, so the partition does not change, but the membership
probabilities do.

``` r

set.seed(2)
sim <- rblocknorm(100, 30, c(0.5, 0.5), c(0.5, 0.5),
  meanmat = matrix(c(0, 1, 1, 0), 2)
)
unc <- sapply(c(0.5, 1, 2, 4), function(g) {
  fit <- BPDQ(sim$data, 2, 2, size_adjust = FALSE, gamma = g)
  mean(1 - apply(fit$row_prob, 1, max))
})
barplot(unc, names.arg = paste("gamma =", c(0.5, 1, 2, 4)),
        ylab = "Mean row uncertainty", col = "lightblue")
```

![](membership-rules_files/figure-html/unnamed-chunk-5-1.png)

Under the power rule with estimated sizes, a larger `gamma` also resists
the merging described above, because it raises the distance ratios that
compete with the size ratio: \\p\_{ik}/p\_{ik'} =
(q_k/q\_{k'})\\(d\_{ik'}/d\_{ik})^{\gamma}\\.

## Which rule to use

- Well-separated blocks: either rule; `"pd"` is the classical PDQ
  method.
- Overlapping blocks, blocks with different spreads, or categorical
  data: `rule = "exp"`.
- `gamma`: keep 1 unless the memberships are too soft (raise it) or too
  crisp (lower it).

## References

Ben-Israel, A. and Iyigun, C. (2008). Probabilistic D-clustering.
*Journal of Classification*, 25(1), 5–26.
<https://doi.org/10.1007/s00357-008-9002-z>

Govaert, G. and Nadif, M. (2008). Block clustering with Bernoulli
mixture models: comparison of different approaches. *Computational
Statistics & Data Analysis*, 52(6), 3233–3245.
<https://doi.org/10.1016/j.csda.2007.09.007>

Iyigun, C. (2008). *Probabilistic Distance Clustering*. PhD thesis,
Rutgers, The State University of New Jersey.
<https://doi.org/10.7282/T3JW8F81>

Iyigun, C. and Ben-Israel, A. (2008). Probabilistic distance clustering
adjusted for cluster size. *Probability in the Engineering and
Informational Sciences*, 22(4), 603–621.
<https://doi.org/10.1017/S0269964808000351>
