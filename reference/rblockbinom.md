# Generate random binomial block data

Simulates a matrix of ordered category codes \\1, \ldots, m\\: the entry
in block (k, l) is \\1 + Y\\ with \\Y \sim \mathrm{Binomial}(m - 1,
\pi\_{kl})\\. This is the model behind `blockdist = "binomial"` in
[`BPDQ()`](https://kskbhat.github.io/blockclusterPDQ/reference/BPDQ.md).

## Usage

``` r
rblockbinom(row, col, row.size, col.size, probmat, m)

# S3 method for class 'rblockbinom'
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

- probmat:

  K x L matrix of block success probabilities \\\pi\_{kl}\\.

- m:

  Number of categories (at least 2).

- x:

  An object from `rblockbinom()`.

- ...:

  Unused.

## Value

An object of class `rblockbinom`: a list with `data` (codes 1 to m),
`rowclass` and `colclass`.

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
