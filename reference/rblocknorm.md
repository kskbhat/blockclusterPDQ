# Simulate Gaussian block data

Generates a data matrix from Gaussian blocks. The entries of block
cluster \\(k, l)\\ are independent with mean `meanmat[k, l]` and
standard deviation `sigmamat[k, l]`.

## Usage

``` r
rblocknorm(row, col, row.size, col.size, meanmat, sigmamat = 1)

# S3 method for class 'rblocknorm'
print(x, ...)
```

## Arguments

- row, col:

  Numbers of rows and columns.

- row.size, col.size:

  Proportions of the row clusters and of the column clusters.

- meanmat:

  A \\K \times L\\ matrix of the block means.

- sigmamat:

  A \\K \times L\\ matrix of the block standard deviations, or a single
  number for all the blocks. Default is 1. For block variances \\s\\,
  give \\\sqrt{s}\\.

- x:

  An object from `rblocknorm()`.

- ...:

  Not used.

## Value

An object of class `"rblocknorm"`, which is a list with `data` (the data
matrix), `rowclass` and `colclass` (the true row and column clusters).

## See also

[`rblockbinom()`](https://kskbhat.github.io/blockclusterPDQ/reference/rblockbinom.md)
for ordered categories.

## Examples

``` r
sim <- rblocknorm(100, 60, c(0.4, 0.6), c(0.3, 0.3, 0.4),
  meanmat = matrix(c(0, 0, 10, -10, -10, 10), nrow = 2)
)
sim
#> Simulated block data: 100 rows, 60 columns
#> Row cluster sizes:     39 61 
#> Column cluster sizes:  18 16 26 
```
