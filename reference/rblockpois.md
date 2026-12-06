# Generate random Poisson block data

Generate random Poisson block data

## Usage

``` r
rblockpois(row, col, row.size, col.size, lambdamat)

# S3 method for class 'rblockpois'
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

- lambdamat:

  K x L matrix of block Poisson rates.

- x:

  An object from
  [`rblocknorm()`](https://kskbhat.github.io/blockclusterPDQ/reference/rblocknorm.md)
  or `rblockpois()`.

- ...:

  Unused.

## Value

An object of class `rblockpois`: a list with `data`, `rowclass` and
`colclass`.

## Examples

``` r
sim <- rblockpois(100, 100, c(0.4, 0.6), c(0.5, 0.5), matrix(c(1, 3, 2, 4), 2))
dim(sim$data)
#> [1] 100 100
```
