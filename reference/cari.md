# Co-clustering Adjusted Rand Index

CARI of Robert, Vasseur and Brault (2021): the adjusted Rand index
between two block partitions, where the block contingency table is the
Kronecker product of the row and column contingency tables.

## Usage

``` r
cari(row1, col1, row2, col2)
```

## Arguments

- row1, col1:

  Row and column labels of the first co-clustering.

- row2, col2:

  Row and column labels of the second co-clustering.

## Value

The CARI value (1 for identical block partitions).

## References

Robert, V., Vasseur, Y. and Brault, V. (2021). Comparing
high-dimensional partitions with the co-clustering adjusted Rand index.
*Journal of Classification*, 38, 158–186.

## Examples

``` r
cari(c(1, 1, 2, 2), c(1, 2, 2), c(2, 2, 1, 1), c(1, 2, 2))
#> [1] 1
```
