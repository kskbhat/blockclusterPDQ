# blockclusterPDQ: Block Probabilistic Distance Clustering

Simultaneous row and column clustering by block probabilistic distance
(PD) and PDQ clustering, and a Gibbs-posterior Bayesian extension.

## Details

Main functions:

- [`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md)
  fits BPD/BPDQ (`method = "PDBQ"` or `"PDBQJ"`) and Bayesian BPDQ
  (`method = "BBPDQ"`).

- [`bpdq_strategy()`](https://kskbhat.github.io/blockclusterPDQ/reference/bpdq_strategy.md)
  sets initialization, multi-start (xem/XEM) and stopping rules.

- [`bayes_control()`](https://kskbhat.github.io/blockclusterPDQ/reference/bayes_control.md)
  sets priors, learning rate and sampler for BBPDQ.

- [`cari()`](https://kskbhat.github.io/blockclusterPDQ/reference/cari.md)
  computes the co-clustering adjusted Rand index.

- [`rblocknorm()`](https://kskbhat.github.io/blockclusterPDQ/reference/rblocknorm.md),
  [`rblockpois()`](https://kskbhat.github.io/blockclusterPDQ/reference/rblockpois.md)
  simulate Gaussian and Poisson block data.

## Block collapse

With fuzzy memberships following the PD principle exactly (`gamma = 1`,
`assign = "cluster"`), the extremal function is minimized by a partition
in which all block centers coincide once the algorithm runs to
convergence on matrices with many columns (the high-dimensional fuzzy
c-means effect of Winkler, Klawonn and Kruse, 2011). The default
therefore uses hard memberships inside the iterations
(`assign = "classify"`, a CEM-type version) and returns PD membership
probabilities at the solution. `assign = "cluster"` reproduces the
original fuzzy algorithm; with it, `gamma > 1` sharpens memberships and
reduces the collapse.

## References

Winkler, R., Klawonn, F. and Kruse, R. (2011). Fuzzy c-means in high
dimensional spaces. *International Journal of Fuzzy System
Applications*, 1(1), 1–16.

## See also

Useful links:

- <https://github.com/kskbhat/blockclusterPDQ>

- <https://kskbhat.github.io/blockclusterPDQ/>

- Report bugs at <https://github.com/kskbhat/blockclusterPDQ/issues>

## Author

**Maintainer**: Shrikrishna Bhat Kapu <skbhat.in@gmail.com>
([ORCID](https://orcid.org/0009-0000-6180-5783)) \[copyright holder\]
