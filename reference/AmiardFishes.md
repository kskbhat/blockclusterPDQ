# Standardized Amiard fishes data

A standardized data matrix of 23 fishes (rows) measured on 16 variables,
used to illustrate block clustering.

## Usage

``` r
AmiardFishes
```

## Format

A data frame with 23 rows and 17 columns: `Ind.` (fish index) and 16
standardized numeric variables (`rey`, `rgi`, `rca`, `rfi`, `rle`,
`rgt`, `rki`, `rsc`, `rmu`, `wgt`, `l`, `sl`, `whe`, `w`, `wsn`, `dey`).
Drop `Ind.` before clustering, e.g. `as.matrix(AmiardFishes[-1])`.

## Examples

``` r
X <- as.matrix(AmiardFishes[-1])
dim(X)
#> [1] 23 16
```
