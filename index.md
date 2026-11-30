# Routbreak

![Routbreak hexagonal branching transmission
logo](https://raw.githubusercontent.com/peasantxuan/Routbreak/main/man/figures/logo.svg)

### Outbreak reproduction ratios in structured populations

[![R-CMD-check](https://github.com/peasantxuan/Routbreak/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/peasantxuan/Routbreak/actions/workflows/R-CMD-check.yaml)
[![Documentation](https://img.shields.io/badge/docs-pkgdown-087a8c.svg)](https://peasantxuan.github.io/Routbreak/)

Routbreak calculates introduction-specific epidemic emergence
probabilities and outbreak reproduction ratios using multitype branching
processes. `R_ref` describes the global reproduction threshold. Outbreak
probability and `R_ob` describe the risk for an introduction into a
particular population group.

[Get
started](https://peasantxuan.github.io/Routbreak/articles/getting-started.html)
· [Practical
tutorial](https://peasantxuan.github.io/Routbreak/articles/routbreak-practical-tutorial.html)
· [Function
reference](https://peasantxuan.github.io/Routbreak/reference/) ·
[Advanced
inference](https://peasantxuan.github.io/Routbreak/articles/estimating-rob.html)

The package supports Poisson and independent-edge negative-binomial
offspring models, matrix diagnostics, and independent-entry
Poisson–Gamma inference from early transmission data.

## Installation

Routbreak is not yet available from CRAN. Install the development
release from GitHub with:

``` r

install.packages("remotes")
remotes::install_github("peasantxuan/Routbreak")
```

## First analysis

Rows of `R` are infection destinations and columns are infection
sources.

``` r

library(Routbreak)

R <- matrix(
  c(
    1.010, 0.085, 0.005,
    0.095, 0.950, 0.030,
    0.095, 0.040, 1.040
  ),
  nrow = 3,
  byrow = TRUE
)

community <- c("North", "Central", "Coast")
dimnames(R) <- list(destination = community, source = community)

risk <- rob_table(R)
risk
plot(risk, type = "probability")
plot(risk, type = "ratios")
```

The returned table contains community-specific outbreak probabilities,
outbreak reproduction ratios (`R_ob`), local and total reproduction
ratios, and the common reference reproduction ratio (`R_ref`).

## Main functions

| Task | Functions |
|----|----|
| Summarize and plot epidemic risk | [`rob_table()`](https://peasantxuan.github.io/Routbreak/reference/rob_table.md), [`plot()`](https://rdrr.io/r/graphics/plot.default.html) |
| Calculate individual quantities | [`outbreak_prob()`](https://peasantxuan.github.io/Routbreak/reference/outbreak_prob.md), [`r_ob()`](https://peasantxuan.github.io/Routbreak/reference/r_ob.md), [`r_ref()`](https://peasantxuan.github.io/Routbreak/reference/r_ref.md), [`r_local()`](https://peasantxuan.github.io/Routbreak/reference/r_local.md), [`r_total()`](https://peasantxuan.github.io/Routbreak/reference/r_total.md) |
| Import and inspect matrices | [`as_rmatrix()`](https://peasantxuan.github.io/Routbreak/reference/as_rmatrix.md), [`is_irreducible()`](https://peasantxuan.github.io/Routbreak/reference/is_irreducible.md), [`matrix_diagnostics()`](https://peasantxuan.github.io/Routbreak/reference/matrix_diagnostics.md) |
| Scale or construct matrices | [`scale_to_rref()`](https://peasantxuan.github.io/Routbreak/reference/scale_to_rref.md), [`scale_coupling()`](https://peasantxuan.github.io/Routbreak/reference/scale_coupling.md), [`colocation_to_r()`](https://peasantxuan.github.io/Routbreak/reference/colocation_to_r.md) |
| Estimate a matrix | [`infer_R()`](https://peasantxuan.github.io/Routbreak/reference/infer_R.md), [`infer_R_sufficient()`](https://peasantxuan.github.io/Routbreak/reference/infer_R_sufficient.md) |
| Propagate and plot posterior uncertainty | [`estimate_rob()`](https://peasantxuan.github.io/Routbreak/reference/estimate_rob.md), [`plot()`](https://rdrr.io/r/graphics/plot.default.html) |

`scale_coupling(R, factor = 0.5)` halves only the between-community
entries; within-community transmission stays fixed and `R_ref` can
change. This is a matrix scenario, not a calibrated travel restriction.

For independent-edge negative-binomial offspring, supply
`offspring = "nb"` and the overdispersion parameter `omega`:

``` r

rob_table(R, offspring = "nb", omega = 0.7)
```

## Estimation requires an explicit prior

The Poisson–Gamma inference module estimates directed matrix entries
from generation-resolved transmission links or sufficient statistics.
Users must provide proper Gamma shape and rate parameters. A universal
per-edge prior is not supplied because its implied prior for total
reproduction changes with the number of communities.

``` r

transmissions <- data.frame(
  generation = rep(1L, 4),
  source = c("A", "B", "A", "B"),
  destination = c("A", "A", "B", "B"),
  transmissions = c(12L, 4L, 3L, 16L)
)

fit <- infer_R(
  transmissions,
  initial_cases = c(A = 10, B = 20),
  prior_shape = 1,
  prior_rate = 1.6
)
fit$mle
```

Scalar priors apply to every non-structural edge; matrices allow
edge-specific elicitation. The inference tutorial demonstrates how to
start from a prior on each source’s total reproduction and allocate it
across destinations.

## Documentation

Start with:

- [Getting started with
  Routbreak](https://peasantxuan.github.io/Routbreak/articles/getting-started.html)
- [Function
  reference](https://peasantxuan.github.io/Routbreak/reference/)
- [Practical
  tutorial](https://peasantxuan.github.io/Routbreak/articles/routbreak-practical-tutorial.html),
  including an age-structured Italian POLYMOD application through
  `socialmixr`

Advanced tutorials:

- [Overdispersed offspring
  distributions](https://peasantxuan.github.io/Routbreak/articles/negative-binomial.html)
- [Estimating outbreak reproduction ratios from early transmission
  data](https://peasantxuan.github.io/Routbreak/articles/estimating-rob.html)

The practical tutorial uses `socialmixr`’s Italian POLYMOD survey
interface to estimate a 17-age-group mean contact matrix. Under an
explicitly illustrative uniform per-contact transmission assumption, it
transposes that matrix to Routbreak’s destination-row/source-column
convention and normalizes it to `R_ref = 1.5`. The resulting
reproduction matrix is a teaching scenario, not a directly observed
estimate for an Italian epidemic. Routbreak does not copy or
redistribute the POLYMOD records or the derived matrix; the website
builds the example through the suggested CRAN package `socialmixr`. The
underlying POLYMOD dataset is version 1.1, DOI 10.5281/zenodo.1157934,
licensed CC BY-NC 4.0.

## Assumptions and unsupported regimes

Routbreak uses a fixed nonnegative reproduction matrix during the
stochastic early phase. Outbreak probability is the probability of
non-extinction, not a final attack rate.

Poisson
[`r_ob()`](https://peasantxuan.github.io/Routbreak/reference/r_ob.md)
supports supercritical irreducible matrices, primitive irreducible
matrices at or below threshold through the published continuation, and
diagonal matrices representing independent communities. General
reducible non-diagonal matrices and periodic continuation cases are
reported rather than assigned an invented value. Negative-binomial
[`r_ob()`](https://peasantxuan.github.io/Routbreak/reference/r_ob.md)
requires positive outbreak probabilities because the paper does not
derive its zero-probability continuation.

Matrix inference uses an independent-entry Poisson likelihood with
proper Gamma priors. It is not a negative-binomial likelihood or a
structured model that fixes a normalized mixing matrix and estimates
only a scalar multiplier.

## Citation

The scientific framework is described in:

> Wang B, Valdano E (2026). Redefining and estimating the early-phase
> reproduction ratio for epidemic outbreaks in spatially structured
> populations. *PLOS Computational Biology*, 22(7), e1014425.
> <https://doi.org/10.1371/journal.pcbi.1014425>

Use `citation("Routbreak")` for the separate package and paper
citations. Routbreak does not currently have a software DOI.

## License

Routbreak is distributed under the MIT License. The software license
does not grant permission to redistribute third-party research data. The
public repository contains no Italian or Canadian research dataset.
