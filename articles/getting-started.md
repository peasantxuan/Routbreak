# Getting started with Routbreak

## Install Routbreak

Routbreak is available from its public GitHub repository. Install it
once, then load it in each new R session:

``` r

install.packages("remotes")
remotes::install_github("peasantxuan/Routbreak")
library(Routbreak)
```

## Define a weakly coupled city network

Routbreak describes the stochastic early phase of an epidemic in
connected communities. The reproduction matrix uses **destination rows
and source columns**: `R[i, j]` is the expected number of infections in
community `i` caused by one infected individual in community `j`.

The following hypothetical three-city system is supercritical and weakly
coupled. Every directed connection exists, but each cross-city entry is
less than one tenth of its source city’s within-city entry. Copy the
complete block into a fresh R session after installing the package.

``` r

library(Routbreak)

community <- c("North", "Central", "Coast")
R <- matrix(
  c(
    1.010, 0.085, 0.005,
    0.095, 0.950, 0.030,
    0.095, 0.040, 1.040
  ),
  nrow = 3,
  byrow = TRUE,
  dimnames = list(destination = community, source = community)
)

risk <- rob_table(R)
risk
#>   community outbreak_probability     R_ob R_local R_total    R_ref
#> 1     North            0.2357848 1.140472    1.01   1.200 1.105774
#> 2   Central            0.1745784 1.098996    0.95   1.075 1.105774
#> 3     Coast            0.1492449 1.082992    1.04   1.075 1.105774
```

Each row of `risk` answers a question about an introduction into the
named source community:

- `outbreak_probability` is the probability that the branching process
  does not become extinct;
- `R_ob` compares expected offspring conditional on epidemic emergence
  with expected offspring conditional on extinction;
- `R_local` is the diagonal entry of `R`, counting infections that
  remain in the source community;
- `R_total` is the full source-column sum, counting infections generated
  in every destination; and
- `R_ref` is the spectral radius of the complete system and therefore
  has the same value in every row.

Coast has the highest `R_local` (1.04), yet the lowest outbreak
probability (0.149). North has a lower `R_local` (1.01), but a higher
outbreak probability (0.236). Within-city transmission alone misses the
full network paths available to an introduced infection.

Central and Coast both have the same `R_total` (1.075), yet their
outbreak probabilities are 0.175 and 0.149, respectively. Central sends
0.085 expected infections to North and 0.040 to Coast, exporting 0.125
in total. Coast sends only 0.005 to North and 0.030 to Central,
exporting 0.035. North has the highest outbreak probability here. Thus,
even when `R_total` is identical, the destinations reached by secondary
infections affect transmission-chain survival.

`R_ref` characterizes the global epidemic threshold, whereas `R_ob`
characterizes survival-conditioned reproduction following an
introduction into a particular community. The two quantities answer
different questions.

``` r

local({
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)
  x <- seq_len(nrow(risk))
  probabilities <- risk$outbreak_probability
  probability_upper <- min(
    1, max(0.10, ceiling(max(probabilities) * 1.2 / 0.05) * 0.05)
  )
  probability_ticks <- pretty(c(0, probability_upper), n = 6)
  probability_ticks <- probability_ticks[
    probability_ticks >= 0 & probability_ticks <= probability_upper
  ]
  par(mar = c(4.2, 4.2, 1.2, 0.8))
  plot(
    x, probabilities,
    type = "p", pch = 16, cex = 1.35, col = "#0072B2", xaxt = "n",
    ylim = c(0, probability_upper), yaxt = "n", xlab = "Introduction community",
    ylab = "Outbreak probability"
  )
  axis(1, at = x, labels = risk$community)
  axis(2, at = probability_ticks, las = 1)
  text(
    x, probabilities,
    labels = sprintf("%.3f", probabilities),
    pos = ifelse(probabilities > 0.88 * probability_upper, 1, 3),
    cex = 0.82, col = "#0072B2"
  )
})
```

![Outbreak probability for an introduction into each community in the
hypothetical
example.](getting-started_files/figure-html/first-probability-plot-1.png)

Outbreak probability for an introduction into each community in the
hypothetical example.

``` r

local({
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par), add = TRUE)
  par(mar = c(4.2, 4.2, 3.2, 0.8))
  x <- seq_len(nrow(risk))
  ratio_range <- range(unlist(risk[c("R_ob", "R_local", "R_total", "R_ref")]))
  ratio_padding <- max(0.08 * diff(ratio_range), 0.02)
  ratio_limits <- ratio_range + c(-ratio_padding, ratio_padding)
  matplot(x, risk[c("R_ob", "R_local", "R_total")], type = "o", xaxt = "n", xlim = c(0.8, 3.2),
          pch = c(16, 17, 15), lty = c(1, 2, 3), lwd = 2,
          col = c("#0072B2", "#D55E00", "#6A51A3"),
          ylim = ratio_limits,
          xlab = "Introduction community", ylab = "Reproduction ratio")
  abline(h = unique(risk$R_ref), col = "#009E73", lty = 4, lwd = 2)
  axis(1, at = x, labels = risk$community)
  legend("top", inset = c(0, -0.28), xpd = NA, horiz = TRUE,
         legend = c(expression(R[ob]), expression(R[local]), expression(R[total]), expression(R[ref])),
         col = c("#0072B2", "#D55E00", "#6A51A3", "#009E73"),
         lty = c(1, 2, 3, 4), pch = c(16, 17, 15, NA), lwd = 2, bty = "n")
})
```

![Outbreak, local, total, and system-level reproduction ratios for the
weakly coupled
cities.](getting-started_files/figure-html/first-ratio-plot-1.png)

Outbreak, local, total, and system-level reproduction ratios for the
weakly coupled cities.

For Poisson offspring and positive outbreak probability,
`R_ob = -log(1-p)/p` is a strictly increasing transformation of `p`, so
it gives exactly the same ordering of introduction locations. Its value
is to express a survival-conditioned offspring contrast on a
reproduction-ratio scale for direct comparison with `R_local`,
`R_total`, and `R_ref`. For independent-edge negative-binomial
offspring, `R_ob` is not generally determined by `p` alone, and the
rankings can differ; see the [negative-binomial
tutorial](https://peasantxuan.github.io/Routbreak/articles/negative-binomial.md).

## The four reproduction quantities

The individual functions behind
[`rob_table()`](https://peasantxuan.github.io/Routbreak/reference/rob_table.md)
are useful when only one quantity is needed.

``` r

r_ref(R)    # system-level reference reproduction ratio
#> [1] 1.105774
r_local(R)  # infections that remain within each source community
#>   North Central   Coast 
#>    1.01    0.95    1.04
r_total(R)  # infections generated anywhere by each source community
#>   North Central   Coast 
#>   1.200   1.075   1.075
p <- outbreak_prob(R)
r_ob(R, p)  # supplied p is checked against the maximal fixed point
#>    North  Central    Coast 
#> 1.140472 1.098996 1.082992
```

For Poisson offspring, outbreak probabilities satisfy

``` math
p_i = 1 - \exp\left(-\sum_j R_{ji}p_j\right).
```

Here $`p_i`$ refers to an introduction in source community $`i`$. The
matrix is transposed in the fixed point because `R[j, i]` describes
infections generated by source `i` in destination `j`.

For positive $`p_i`$, the Poisson outbreak reproduction ratio is

``` math
R_i^{ob}=\frac{-\log(1-p_i)}{p_i}
          =\frac{\sum_jR_{ji}p_j}{p_i}.
```

Consequently, $`R_i^{ob}>1`$ whenever $`p_i>0`$. Whether `R_ob` exceeds
one is therefore not, by itself, evidence that a community benefits from
network connections. Compare its magnitude and spatial variation across
introduction locations and with `R_local`, `R_total`, and the common
`R_ref`.

## Further exploration: change overall transmissibility

[`scale_to_rref()`](https://peasantxuan.github.io/Routbreak/reference/scale_to_rref.md)
changes the system-level reproduction ratio without changing the
relative entries of the matrix.

``` r

targets <- c(0.8, 1.0, 1.2, 1.5, 2.0)
scaled_results <- do.call(rbind, lapply(targets, function(target) {
  scaled <- scale_to_rref(R, target)
  transform(rob_table(scaled), target_R_ref = target)
}))

colors <- c("#0072B2", "#D55E00", "#009E73")
local({
old_par <- par(no.readonly = TRUE)
on.exit(par(old_par), add = TRUE)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 1.5, 0.8))
plot(
  NA, xlim = range(targets),
  ylim = c(0, max(scaled_results$outbreak_probability)),
  xlab = expression(R[ref]), ylab = "Outbreak probability"
)
for (name in community) {
  selected <- scaled_results$community == name
  lines(
    scaled_results$target_R_ref[selected],
    scaled_results$outbreak_probability[selected],
    type = "o", col = colors[match(name, community)]
  )
}

plot(
  NA, xlim = range(targets), ylim = range(scaled_results$R_ob),
  xlab = expression(R[ref]), ylab = expression(R[ob])
)
for (name in community) {
  selected <- scaled_results$community == name
  lines(
    scaled_results$target_R_ref[selected], scaled_results$R_ob[selected],
    type = "o", col = colors[match(name, community)]
  )
}
legend("topleft", community, col = colors, lty = 1, pch = 1, bty = "n")
})
```

![Outbreak probability and outbreak reproduction ratio as the same
spatial matrix is scaled to different reference reproduction
ratios.](getting-started_files/figure-html/transmissibility-1.png)

Outbreak probability and outbreak reproduction ratio as the same spatial
matrix is scaled to different reference reproduction ratios.

Below threshold, an irreducible primitive Poisson matrix has zero
outbreak probability and the published continuation sets every `R_ob` to
`R_ref`. Above threshold, introduction locations can separate because
their routes into the surviving process differ.

## Import a long-format matrix

[`as_rmatrix()`](https://peasantxuan.github.io/Routbreak/reference/as_rmatrix.md)
makes orientation explicit when reproduction means are stored as
directed edges.

``` r

edges <- data.frame(
  source = c("A", "A", "B", "B"),
  destination = c("A", "B", "A", "B"),
  expected_infections = c(1.1, 0.1, 0.2, 0.9)
)

as_rmatrix(
  edges,
  source = "source",
  destination = "destination",
  value = "expected_infections"
)
#>            source
#> destination   A   B
#>           A 1.1 0.2
#>           B 0.1 0.9
```

Rows of the resulting matrix are destinations and columns are sources.
By default, every directed pair must be present. An explicit row with
value zero creates a zero entry; an absent row is treated as unobserved
and causes an error. Set `missing = "zero"` only when the scientific
data definition makes absence equivalent to zero.

## Check matrix structure

``` r

is_irreducible(R)
#> [1] TRUE
```

`TRUE` means every city is reachable from every other through directed
transmission paths. See
[`matrix_diagnostics()`](https://peasantxuan.github.io/Routbreak/reference/matrix_diagnostics.md)
for a more detailed structural report.

## Assumptions and supported cases

The calculation is an early-epidemic, multitype branching-process
approximation with a fixed nonnegative reproduction matrix. Extinction
means that the transmission chain eventually ends. Outbreak probability
is not the final attack rate and does not describe epidemic size after
emergence.

Poisson
[`r_ob()`](https://peasantxuan.github.io/Routbreak/reference/r_ob.md)
supports supercritical irreducible systems, primitive irreducible
systems at or below threshold through the published continuation, and
diagonal matrices as independent communities. General reducible
non-diagonal matrices and periodic continuation cases are reported
rather than assigned an invented value. The advanced [overdispersion
tutorial](https://peasantxuan.github.io/Routbreak/articles/negative-binomial.md)
covers independent-edge negative-binomial offspring; the [inference
tutorial](https://peasantxuan.github.io/Routbreak/articles/estimating-rob.md)
covers estimation from directed transmission data.

## Scientific reference

The definitions and continuation are from Wang B and Valdano E (2026),
“Redefining and estimating the early-phase reproduction ratio for
epidemic outbreaks in spatially structured populations,” *PLOS
Computational Biology* 22(7): e1014425.
<https://doi.org/10.1371/journal.pcbi.1014425>
