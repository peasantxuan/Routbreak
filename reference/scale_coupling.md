# Scale transmission between communities

Multiplies every off-diagonal entry of a destination-row/source-column
reproduction matrix by `factor`, leaving within-community transmission
(`diag(R)`) exactly unchanged. This changes intercommunity transmission
links, which may represent mechanisms beyond physical travel. The
reference reproduction ratio is allowed to change; no normalization is
applied. At `factor = 0`, the communities become independent. Other
transformed matrices can become reducible;
[`r_ob()`](https://peasantxuan.github.io/Routbreak/reference/r_ob.md)
continues to enforce its supported structural regimes.

## Usage

``` r
scale_coupling(R, factor)
```

## Arguments

- R:

  A finite, nonnegative square reproduction matrix. `R[i, j]` is the
  expected number of infections in destination `i` caused by one
  infected individual from source `j`.

- factor:

  A finite numeric scalar in `[0, 1]`. Zero removes all intercommunity
  transmission; one returns the original matrix.

## Value

A numeric reproduction matrix with the input dimensions and community
identifiers.

## See also

[`scale_to_rref()`](https://peasantxuan.github.io/Routbreak/reference/scale_to_rref.md)

## Examples

``` r
R <- matrix(c(1.2, 0.1, 0.3, 0.8), 2, byrow = TRUE,
            dimnames = list(c("A", "B"), c("A", "B")))
reduced <- scale_coupling(R, factor = 0.5)
r_ref(reduced)
#> [1] 1.217945
```
