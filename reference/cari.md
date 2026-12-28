# Co-clustering adjusted Rand index

Calculates the Co-clustering Adjusted Rand Index (CARI) between two
block clusterings of the same data matrix. It is used in Bhat Kapu and
Kiruthika (2025) to compare the estimated block clusters with the true
block clusters of simulated data.

## Usage

``` r
cari(row1, col1, row2, col2)
```

## Arguments

- row1, col1:

  Row and column clusters of the first block clustering.

- row2, col2:

  Row and column clusters of the second block clustering.

## Value

A number: 1 when the two block clusterings are the same, and close to 0
when they are unrelated.

## Details

CARI is the adjusted Rand index of the block cluster labels of all the
\\nd\\ entries. The contingency table of the block clusters is the
Kronecker product of the contingency tables of the row clusters and of
the column clusters.

## References

Bhat Kapu, S. and Kiruthika, C. (2025). Block Probabilistic Distance
Clustering: A Unified Framework and Evaluation. Research Square,
preprint.
[doi:10.21203/rs.3.rs-6973596/v1](https://doi.org/10.21203/rs.3.rs-6973596/v1)

## Examples

``` r
# The same clusters with different numbers
cari(c(1, 1, 2, 2), c(1, 2, 2), c(2, 2, 1, 1), c(1, 2, 2))
#> [1] 1
```
