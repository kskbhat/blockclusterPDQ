# Generate random Gaussian block data

Simulates a matrix whose entries are independent Gaussian with mean and
standard deviation given by their (row cluster, column cluster) block.

## Usage

``` r
rblocknorm(row, col, row.size, col.size, meanmat, sigmamat = NULL)

# S3 method for class 'rblocknorm'
print(x, ...)
```

## Arguments

- row:

  Number of rows.

- col:

  Number of columns.

- row.size:

  Row cluster proportions.

- col.size:

  Column cluster proportions.

- meanmat:

  K x L matrix of block means.

- sigmamat:

  K x L matrix of block **standard deviations** (default all 1). For
  block variances `s`, pass `sqrt(s)`.

- x:

  An object from `rblocknorm()` or
  [`rblockpois()`](https://kskbhat.github.io/blockclusterPDQ/reference/rblockpois.md).

- ...:

  Unused.

## Value

An object of class `rblocknorm`: a list with `data`, `rowclass` and
`colclass`.

## Examples

``` r
sim <- rblocknorm(100, 60, c(0.4, 0.6), c(0.3, 0.3, 0.4),
                  meanmat = matrix(c(0, 0, 10, -10, -10, 10), nrow = 2))
table(sim$rowclass)
#> 
#>  1  2 
#> 36 64 
```
