# Simulate binomial block data

Generates a data matrix of ordered categories \\1, \ldots, m\\. The
entries of block cluster \\(k, l)\\ are \\1 + Y\\, where \\Y\\ is
binomial with \\m - 1\\ trials and success probability `probmat[k, l]`.

## Usage

``` r
rblockbinom(row, col, row.size, col.size, probmat, m)

# S3 method for class 'rblockbinom'
print(x, ...)
```

## Arguments

- row, col:

  Numbers of rows and columns.

- row.size, col.size:

  Proportions of the row clusters and of the column clusters.

- probmat:

  A \\K \times L\\ matrix of the block success probabilities.

- m:

  Number of categories (at least 2).

- x:

  An object from `rblockbinom()`.

- ...:

  Not used.

## Value

An object of class `"rblockbinom"`, which is a list with `data` (the
data matrix), `rowclass` and `colclass` (the true row and column
clusters).

## See also

[`rblocknorm()`](https://kskbhat.github.io/blockclusterPDQ/reference/rblocknorm.md)
for Gaussian blocks.

## Examples

``` r
sim <- rblockbinom(100, 40, c(0.5, 0.5), c(0.5, 0.5),
  probmat = matrix(c(0.2, 0.8, 0.6, 0.3), 2), m = 5
)
table(sim$data)
#> 
#>    1    2    3    4    5 
#>  644 1005  972  825  554 
```
