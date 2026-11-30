# Plot a community outbreak-risk table

Uses base R graphics to display the outbreak probabilities or compare
the outbreak, local, total, and reference reproduction ratios returned
by
[`rob_table()`](https://peasantxuan.github.io/Routbreak/reference/rob_table.md).
Rows retain their source-community ordering. Probability axes stay
between zero and one. These are point estimates, not uncertainty
intervals.

## Usage

``` r
# S3 method for class 'routbreak_table'
plot(x, type = c("probability", "ratios"), ...)
```

## Arguments

- x:

  A `routbreak_table` returned by
  [`rob_table()`](https://peasantxuan.github.io/Routbreak/reference/rob_table.md).

- type:

  Either `"probability"` or `"ratios"`.

- ...:

  Named graphical parameters for the initial base plot frame, such as
  `main`. Plot data, type, and axis limits cannot be overridden.

## Value

Invisibly returns `x`.

## See also

[`rob_table()`](https://peasantxuan.github.io/Routbreak/reference/rob_table.md),
[`plot.routbreak_rob_estimate()`](https://peasantxuan.github.io/Routbreak/reference/plot.routbreak_rob_estimate.md)

## Examples

``` r
R <- matrix(c(1.2, 0.2, 0.3, 0.8), 2, byrow = TRUE,
            dimnames = list(c("A", "B"), c("A", "B")))
risk <- rob_table(R)
plot(risk, type = "probability")

plot(risk, type = "ratios")
```
