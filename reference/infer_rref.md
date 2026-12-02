# Infer the reference reproduction ratio with fixed mixing structure

Fits a scalar transmission intensity `r` with `R = r * M`, where `M` has
spectral radius one. Rows of `M` are infection destinations and columns
are infectious sources. The structure is treated as known; only `r` is
inferred. This implements the fixed-structure parametrization used for
the Canadian analysis of Wang and Valdano (2026), without requiring Stan
or the original restricted contact matrix.

## Usage

``` r
infer_rref(
  data,
  initial_cases,
  M,
  prior = c("flat", "gamma"),
  prior_shape = NULL,
  prior_rate = NULL,
  data_mode = c("transmissions", "incidence"),
  level = 0.95
)
```

## Arguments

- data:

  For directed mode, a data frame with `generation`, `source`,
  `destination`, `transmissions`, as in
  [`infer_R()`](https://peasantxuan.github.io/Routbreak/reference/infer_R.md).
  For incidence mode, a data frame with `generation`, `community`,
  `infections`; one row per community and positive integer generation,
  with all generations present.

- initial_cases:

  Named, nonnegative integer generation-zero counts in exactly the row
  and column order of `M`.

- M:

  Fixed finite nonnegative numeric destination-by-source matrix with
  identical ordered row and column identifiers and spectral radius one.
  It specifies relative structure, not overall transmission intensity.

- prior:

  Either `"flat"` (positive improper flat prior) or `"gamma"` (proper
  Gamma prior).

- prior_shape, prior_rate:

  Positive finite scalar shape and rate when `prior = "gamma"`; leave
  both `NULL` for `"flat"`.

- data_mode:

  `"transmissions"` or `"incidence"`.

- level:

  Credible interval level strictly between zero and one.

## Value

A `routbreak_rref_inference` object containing `M`, community IDs, `A`,
`B`, available directed statistics `S` and `E`, prior specification,
posterior shape and rate, posterior mean, median, credible interval,
scalar MLE, generation diagnostics, and the original call. Use
[`estimate_rob()`](https://peasantxuan.github.io/Routbreak/reference/estimate_rob.md)
to propagate its posterior to outbreak risk.

## Details

For `data_mode = "transmissions"`, directed counts give sufficient
statistics `S[i,j]` and previous-generation source exposure `E[j]`,
using the same indexing as
[`infer_R()`](https://peasantxuan.github.io/Routbreak/reference/infer_R.md).
The conditional Poisson likelihood is proportional to `r^A * exp(-B*r)`,
with `A = sum(S)` and `B = sum(E * colSums(M))`. Positive counts where
`M[i,j] = 0` are rejected.

For `data_mode = "incidence"`, `data` must contain complete
generation-wise community incidence, including zero counts. Generation
zero is supplied by `initial_cases`. With
`lambda[t,i] = sum_j M[i,j] * I[t-1,j]`, the conditional Poisson model
gives `A = sum(I[t,i])` and `B = sum(lambda[t,i])` over observed
generations. This mode assumes complete generation counts and no
unmodelled importations. Arbitrary reporting weeks or cumulative totals
are not infection generations. The two data modes need not describe the
same observation process.

A proper shape-rate `Gamma(a,b)` prior yields a `Gamma(a+A,b+B)`
posterior. `prior = "flat"` uses the paper's improper constant density
on positive `r`; its posterior is `Gamma(A+1,B)` only when `B > 0`. The
flat prior is not itself a proper Gamma distribution. The scalar MLE is
`A/B` when `B > 0`, which differs from the posterior mean.

## See also

[`infer_R()`](https://peasantxuan.github.io/Routbreak/reference/infer_R.md),
[`estimate_rob()`](https://peasantxuan.github.io/Routbreak/reference/estimate_rob.md)

## Examples

``` r
ids <- c("A", "B")
M <- matrix(c(0.9, 0.1, 0.2, 0.8), 2, byrow = TRUE,
            dimnames = list(ids, ids))
M <- scale_to_rref(M, 1)
y <- data.frame(generation = rep(1L, 4),
                source = c("A", "B", "A", "B"),
                destination = c("A", "A", "B", "B"),
                transmissions = c(9L, 2L, 1L, 8L))
fit <- infer_rref(y, c(A = 10, B = 10), M)
fit$mle
#> [1] 1
fit$posterior_interval
#>     lower     upper 
#> 0.6499665 1.5444189 
```
