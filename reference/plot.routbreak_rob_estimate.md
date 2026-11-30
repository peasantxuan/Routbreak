# Plot posterior outbreak-risk estimates

Plots posterior medians and equal-tail credible intervals stored in an
[`estimate_rob()`](https://peasantxuan.github.io/Routbreak/reference/estimate_rob.md)
result. It does not draw new posterior matrices. The interval level is
taken from the fitted result; intervals remain conditional on its model,
prior, observations, and successful numerical draws.

## Usage

``` r
# S3 method for class 'routbreak_rob_estimate'
plot(x, type = c("R_ob", "probability"), ...)
```

## Arguments

- x:

  A `routbreak_rob_estimate` returned by
  [`estimate_rob()`](https://peasantxuan.github.io/Routbreak/reference/estimate_rob.md).

- type:

  Either `"R_ob"` or `"probability"`.

- ...:

  Named graphical parameters for the initial base plot frame, such as
  `main`. Plot data, type, and axis limits cannot be overridden.

## Value

Invisibly returns `x`.

## See also

[`estimate_rob()`](https://peasantxuan.github.io/Routbreak/reference/estimate_rob.md),
[`plot.routbreak_table()`](https://peasantxuan.github.io/Routbreak/reference/plot.routbreak_table.md)

## Examples

``` r
S <- matrix(12, 1, 1, dimnames = list("A", "A"))
fit <- infer_R_sufficient(S, c(A = 10), prior_shape = 1, prior_rate = 1)
posterior <- estimate_rob(fit, draws = 20, seed = 1)
plot(posterior, type = "probability")
```
