# Exponential BPDQ clustering

``` r

library(blockclusterPDQ)
```

[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
has two membership rules. The rule `"pd"` is the BPDQ principle of Bhat
Kapu and Kiruthika (2025), and the rule `"exp"` is its exponential
version. This article gives the equations of both rules for the rows.
The equations for the columns are the same with the rows and the columns
interchanged. For simplicity \\p\_{ik}\\ denotes
\\p\_{k\cdot}(\mathbf{x}\_{i\cdot})\\, \\d\_{ik}\\ denotes
\\d\_{k\cdot}(\mathbf{x}\_{i\cdot})\\ and \\q_k\\ denotes
\\q\_{k\cdot}\\.

## BPDQ rule

Given the column clusters, the extremal function of the rows is

\\ \sum\_{i,k} \frac{p\_{ik}^2\\ d\_{ik}}{q_k} \quad \text{subject to}
\quad \sum_k p\_{ik} = 1, \quad \sum_k q_k = n. \\

Differentiating the Lagrangian with respect to \\p\_{ik}\\ and \\q_k\\
and equating to zero gives

\\ p\_{ik} = \frac{q_k/d\_{ik}}{\sum_a q_a/d\_{ia}}, \qquad q_k = n\\
\frac{\sqrt{S_k}}{\sum_a \sqrt{S_a}}, \qquad S_k = \sum_i p\_{ik}^2\\
d\_{ik}. \\

The size of a cluster is large when the distances inside the cluster are
large.

### Effect of the cluster sizes

With hard memberships \\S_k\\ is the sum of the distances in cluster
\\k\\. On substituting \\q_k\\, the extremal function becomes

\\ \mathcal{F}^{\*} = \frac{1}{n}\Bigl(\sum_k \sqrt{S_k}\Bigr)^2. \\

If two clusters \\a\\ and \\b\\ are merged into one cluster with
distance sum \\S\_{ab}\\, this function decreases when

\\ S\_{ab} \< S_a + S_b + 2\sqrt{S_a S_b}. \\

For \\S_a = S_b = S\\ the condition is \\S\_{ab} \< 4S\\. Hence, when
two clusters overlap, the merged cluster can have a smaller extremal
function than the two true clusters. This is the reason for a cluster
becoming empty after the size update.

## Exponential rule

The exponential rule minimizes

\\ \sum\_{i,k} p\_{ik}\\ \gamma d\_{ik} + \sum\_{i,k} p\_{ik}
\ln\frac{p\_{ik}}{q_k} \quad \text{subject to} \quad \sum_k p\_{ik} = 1,
\quad \sum_k q_k = 1. \\

Differentiating the Lagrangian with respect to \\p\_{ik}\\ gives
\\\gamma d\_{ik} + \ln p\_{ik} + 1 - \ln q_k - \rho_i = 0\\, and with
respect to \\q_k\\ gives \\-\sum_i p\_{ik}/q_k + \rho = 0\\. On solving,

\\ p\_{ik} = \frac{q_k\\ e^{-\gamma d\_{ik}}}{\sum_a q_a\\ e^{-\gamma
d\_{ia}}}, \qquad q_k = \frac{1}{n}\sum_i p\_{ik}. \\

The size of a cluster is now the proportion of the rows in the cluster.
It does not depend on the distances. In the probabilistic distances
\\d\_{kl}(x\_{ij}) = \ln M(x\_{ij}) - \ln f(x\_{ij}; \theta\_{kl})\\,
the term \\\ln M(x\_{ij})\\ is the same for every cluster and cancels
from \\p\_{ik}\\. With \\\gamma = 1\\ the clusters are therefore
obtained from the block densities directly.

## Comparison

Both rules are compared on blocks with unequal cluster sizes. The table
has the mean CARI over six data sets.

``` r

settings <- list(
  "separated" = list(mean = c(0, 3, 6, 6, 0, 3), sd = 1),
  "overlapping" = list(mean = c(0, 1, 2, 2, 0, 1), sd = 2),
  "unequal variances" = list(mean = c(0, 1, 2, 2, 0, 1), sd = matrix(c(0.5, 1, 2, 2, 0.5, 1), 3))
)
mean_cari <- function(st, rule) {
  mean(sapply(1:6, function(s) {
    set.seed(s)
    sim <- rblocknorm(150, 40, c(0.2, 0.3, 0.5), c(0.3, 0.7),
      meanmat = matrix(st$mean, 3), sigmamat = st$sd
    )
    fit <- suppressWarnings(BPDQ(sim$data, 3, 2, rule = rule, nstart = 5))
    cari(sim$rowclass, sim$colclass, fit$row_mem, fit$col_mem)
  }))
}
round(t(sapply(settings, function(st) c(pd = mean_cari(st, "pd"), exp = mean_cari(st, "exp")))), 2)
#>                     pd  exp
#> separated         1.00 1.00
#> overlapping       0.86 0.86
#> unequal variances 0.99 1.00
```

The exponential rule is suitable when the blocks overlap strongly or
have unequal variances.

## The value of gamma

The argument `gamma` changes the memberships. With a larger value the
memberships are closer to zero and one.

``` r

set.seed(2)
sim <- rblocknorm(100, 30, c(0.5, 0.5), c(0.5, 0.5), matrix(c(0, 1, 1, 0), 2))
gammas <- c(0.5, 1, 2, 4)
uncertainty <- sapply(gammas, function(g) {
  fit <- BPDQ(sim$data, 2, 2, size_adjust = FALSE, gamma = g)
  mean(1 - apply(fit$row_prob, 1, max))
})
barplot(uncertainty,
  names.arg = paste("gamma =", gammas),
  ylab = "Mean row uncertainty", col = "lightblue"
)
```

![](membership-rules_files/figure-html/unnamed-chunk-3-1.png)

## References

Bhat Kapu, Shrikrishna, and C Kiruthika. 2025. *Block Probabilistic
Distance Clustering: A Unified Framework and Evaluation*.
<https://doi.org/10.21203/rs.3.rs-6973596/v1>.
