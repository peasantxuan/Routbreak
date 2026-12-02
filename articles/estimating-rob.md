# Estimating outbreak reproduction ratios from early transmission data

## What does the model estimate?

Routbreak estimates the directed reproduction matrix from early
transmission counts. An entry `R[i, j]` is the expected number of
infections in destination community `i` caused by one infectious person
from source community `j`. The likelihood assumes independent Poisson
counts for each directed edge; proper Gamma priors describe uncertainty
before observing these counts. The method follows Wang and Valdano
(2026), <https://doi.org/10.1371/journal.pcbi.1014425>.

Routbreak offers two inference strategies:
[infer_rref()](https://peasantxuan.github.io/Routbreak/reference/infer_rref.md)
estimates one global intensity for a fixed normalized mixing structure,
while
[infer_R()](https://peasantxuan.github.io/Routbreak/reference/infer_R.md)
estimates separate matrix entries. This article focuses on the latter.
See [Two approaches to estimating outbreak
risk](https://peasantxuan.github.io/Routbreak/articles/inference-methods.md)
for a comparison on the same synthetic data.

The result is a posterior distribution over complete matrices. Applying
[`estimate_rob()`](https://peasantxuan.github.io/Routbreak/reference/estimate_rob.md)
to these matrices gives posterior uncertainty for outbreak probability
and `R_ob`, conditional on the model, prior, and observations. Aggregate
incidence alone cannot identify every directed matrix entry. If
$`Y_{tij}`$ counts transmissions from source $`j`$ to destination $`i`$
in generation $`t`$, the sufficient statistics are
$`S_{ij}=\sum_tY_{tij}`$ and $`E_j=\sum_tI_j(t-1)`$, where $`I_j(t-1)`$
is the number of infectious source-$`j`$ cases in the preceding
generation.

## Prepare transmission data

Suppose 10 infectious people in A and 20 in B make up generation zero.
The following synthetic pair records describe their 35 directed
transmissions. Each `generation` labels the **infected person’s**
generation; these sources belong to the preceding generation. Case IDs
identify pairs but are not inputs to
[`infer_R()`](https://peasantxuan.github.io/Routbreak/reference/infer_R.md)
after aggregation.

``` r

source_case_id <- c(
  rep(paste0("A", 1:10), length.out = 12),
  rep(paste0("B", 1:20), length.out = 4),
  rep(paste0("A", 1:10), length.out = 3),
  rep(paste0("B", 1:20), length.out = 16)
)
pairs <- data.frame(
  source_case_id = source_case_id,
  infected_case_id = sprintf("G1-%02d", seq_len(35)),
  generation = 1L,
  source_community = rep(c("A", "B", "A", "B"), c(12, 4, 3, 16)),
  destination_community = rep(c("A", "A", "B", "B"), c(12, 4, 3, 16))
)
head(pairs, 4)
#>   source_case_id infected_case_id generation source_community
#> 1             A1            G1-01          1                A
#> 2             A2            G1-02          1                A
#> 3             A3            G1-03          1                A
#> 4             A4            G1-04          1                A
#>   destination_community
#> 1                     A
#> 2                     A
#> 3                     A
#> 4                     A

transmissions <- aggregate(
  rep(1L, nrow(pairs)),
  by = list(
    generation = pairs$generation,
    source = pairs$source_community,
    destination = pairs$destination_community
  ),
  FUN = sum
)
names(transmissions)[4] <- "transmissions"
initial_cases <- c(A = 10L, B = 20L)
transmissions
#>   generation source destination transmissions
#> 1          1      A           A            12
#> 2          1      B           A             4
#> 3          1      A           B             3
#> 4          1      B           B            16
```

Every pair is one observed or inferred source-to-recipient link; the
table passed to
[`infer_R()`](https://peasantxuan.github.io/Routbreak/reference/infer_R.md)
counts links by generation, source, and destination. There are 30
initial infectious cases and 35 recorded transmissions. The four A/B
cells all have positive counts here. In real contact-tracing data, an
unrecorded link is not automatically a known zero: incomplete
observation requires an explicit missingness model or justified
completeness assumptions.

## Fit the reproduction matrix

Routbreak requires explicit priors because no single prior is
appropriate across all population structures and spatial scales. Here we
choose a source-total prior $`T_j\sim\operatorname{Gamma}(2,1.6)`$ in
**shape-rate** form, with mean 1.25. Equal allocation to two
destinations gives each independent edge a
$`\operatorname{Gamma}(1,1.6)`$ prior. Their shapes sum to 2 and their
common rate stays 1.6, so each source-column total has the stated prior.
This is an illustration; substantive prior choices should reflect the
study.

``` r

community <- names(initial_cases)
prior_shape <- matrix(2 / length(community), 2, 2,
                      dimnames = list(community, community))
prior_rate <- matrix(1.6, 2, 2,
                     dimnames = list(community, community))
fit <- infer_R(
  transmissions, initial_cases,
  prior_shape = prior_shape, prior_rate = prior_rate
)
fit$mle
#>     A   B
#> A 1.2 0.2
#> B 0.3 0.8
fit$posterior_mean
#>           A         B
#> A 1.1206897 0.2314815
#> B 0.3448276 0.7870370
```

For source $`j`$, $`E_j`$ counts infectious cases exposed to
transmission. The maximum-likelihood estimate is
$`\widehat R_{ij}=S_{ij}/E_j`$ when $`E_j>0`$. Here the MLE has
destination rows A/B and source columns A/B:
$`\bigl(\begin{smallmatrix}1.2&0.2\\0.3&0.8\end{smallmatrix}\bigr)`$.
The posterior mean also uses the stated prior: its shape is prior shape
plus $`S_{ij}`$ and its rate is prior rate plus $`E_j`$. Thus the
posterior mean is not the MLE. Zero source exposure makes a
non-structural MLE unidentified, not zero.

## Why source exposure uses the previous generation

Generation 1 is generated by generation 0; generation 2 is generated by
generation 1. This small example shows the required shift.

``` r

multi <- data.frame(
  generation = c(rep(1L, 4), rep(2L, 4)),
  source = rep(c("A", "B", "A", "B"), 2),
  destination = rep(c("A", "A", "B", "B"), 2),
  transmissions = c(1, 0, 1, 1, 1, 1, 0, 1)
)
multi_fit <- infer_R(
  multi, initial_cases = c(A = 2, B = 1),
  prior_shape = prior_shape, prior_rate = prior_rate
)
multi_fit$infections_by_generation
#>           community
#> generation A B
#>          0 2 1
#>          1 1 2
#>          2 2 1
multi_fit$E
#> A B 
#> 3 3
```

The source exposures are A = 3 and B = 3: generation-zero and
generation-one source cases contribute, while generation-two infections
do not yet contribute exposure. If validated sufficient statistics are
already available, use
`infer_R_sufficient(S, E, prior_shape, prior_rate)`.

## Propagate uncertainty to outbreak risk

Draw complete matrices from the Gamma posterior and calculate outbreak
risk for each one. The inference likelihood remains Poisson, regardless
of the separate negative-binomial offspring sensitivity tools.

``` r

posterior <- estimate_rob(
  fit, draws = 2000, seed = 2026,
  level = 0.95, return_draws = TRUE
)
posterior$summary[, c(
  "community", "R_ob_median", "R_ob_lower", "R_ob_upper",
  "outbreak_probability_median", "outbreak_probability_lower",
  "outbreak_probability_upper"
)]
#>   community R_ob_median R_ob_lower R_ob_upper outbreak_probability_median
#> A         A    1.313418  0.8910589   1.992283                   0.4358897
#> B         B    1.150105  0.8910589   1.510650                   0.2491463
#>   outbreak_probability_lower outbreak_probability_upper
#> A                          0                   0.794694
#> B                          0                   0.589661
posterior$diagnostics$failure_fraction
#> [1] 0
```

``` r

plot(posterior, type = "R_ob")
```

![Posterior median and 95% credible interval for the outbreak
reproduction ratio by introduction
community.](estimating-rob_files/figure-html/posterior-rob-plot-1.png)

Posterior median and 95% credible interval for the outbreak reproduction
ratio by introduction community.

``` r

plot(posterior, type = "probability")
```

![Posterior median and 95% credible interval for outbreak probability.
Subcritical posterior matrices contribute zero outbreak
probability.](estimating-rob_files/figure-html/posterior-probability-plot-1.png)

Posterior median and 95% credible interval for outbreak probability.
Subcritical posterior matrices contribute zero outbreak probability.

These are Bayesian **credible intervals**, not frequentist confidence
intervals. For final analyses, use more posterior draws and multiple
seeds to check Monte Carlo stability of tail quantiles.

## What do the posterior results mean?

For an introduction in A, the posterior median outbreak probability is
0.436, with 95% credible interval 0.000 to 0.795. The interval reaches
zero despite the positive median.

``` r

subcritical_fraction <- mean(posterior$R_ref_draws <= 1)
subcritical_fraction
#> [1] 0.101
```

10.1% of successful sampled matrices are subcritical or critical. Their
Poisson outbreak probabilities are zero: under those plausible matrices,
transmission chains eventually go extinct with probability one. The data
therefore leave substantial uncertainty, conditional on the prior,
likelihood, and observed links. This is not a frequentist test, and zero
eventual outbreak probability does not mean zero cases were observed.
For supported primitive matrices, the published subcritical continuation
sets `R_ob` equal to that draw’s `R_ref`; their lower credible limits
can therefore coincide.

## What changes with ten times more data?

To illustrate statistical precision, multiply **both** initial case
counts and all four directed transmission counts by ten. This is a
hypothetical larger dataset with the same observed rates, not new
epidemic evidence. We reuse the same prior and interval level.

``` r

transmissions_10 <- transmissions
transmissions_10$transmissions <- 10L * transmissions$transmissions
initial_cases_10 <- 10L * initial_cases
fit_10 <- infer_R(
  transmissions_10, initial_cases_10,
  prior_shape = prior_shape, prior_rate = prior_rate
)
posterior_10 <- estimate_rob(
  fit_10, draws = 2000, seed = 2027,
  level = 0.95, return_draws = TRUE
)

A_original <- posterior$summary[posterior$summary$community == "A", ]
A_tenfold <- posterior_10$summary[posterior_10$summary$community == "A", ]
sample_comparison <- data.frame(
  sample = c("Original", "Tenfold hypothetical"),
  median = c(A_original$outbreak_probability_median,
             A_tenfold$outbreak_probability_median),
  lower = c(A_original$outbreak_probability_lower,
            A_tenfold$outbreak_probability_lower),
  upper = c(A_original$outbreak_probability_upper,
            A_tenfold$outbreak_probability_upper),
  interval_width = c(
    A_original$outbreak_probability_upper - A_original$outbreak_probability_lower,
    A_tenfold$outbreak_probability_upper - A_tenfold$outbreak_probability_lower
  ),
  subcritical_fraction = c(
    subcritical_fraction, mean(posterior_10$R_ref_draws <= 1)
  )
)
print(sample_comparison, digits = 3, row.names = FALSE)
#>                sample median lower upper interval_width subcritical_fraction
#>              Original  0.436 0.000 0.795          0.795                0.101
#>  Tenfold hypothetical  0.476 0.277 0.631          0.354                0.000
```

The larger hypothetical sample has a narrower interval because exposure
and transmission counts rise at fixed observed rates. It illustrates
greater precision under the assumed observation model. If no sampled
matrix is subcritical, this means **none of the sampled posterior
matrices** were subcritical; it does not prove that the posterior
probability is exactly zero.

## Prior sensitivity analysis

These source-total priors all have mean 1.25 but different variance:
$`\operatorname{Gamma}(2,1.6)`$, $`\operatorname{Gamma}(4,3.2)`$, and
$`\operatorname{Gamma}(8,6.4)`$. Divide each total shape equally over
the two destinations and keep its rate common within each source column.
Fit the **same original data** for each prior, using 2,000 posterior
draws and a fixed seed.

``` r

prior_choices <- data.frame(
  total_shape = c(2, 4, 8), total_rate = c(1.6, 3.2, 6.4)
)
prior_sensitivity <- do.call(rbind, lapply(seq_len(nrow(prior_choices)), function(k) {
  choice <- prior_choices[k, ]
  alternative <- infer_R(
    transmissions, initial_cases,
    prior_shape = choice$total_shape / length(community),
    prior_rate = choice$total_rate
  )
  draws <- estimate_rob(
    alternative, draws = 2000, seed = 2026,
    level = 0.95, return_draws = TRUE
  )
  A <- draws$summary[draws$summary$community == "A", ]
  data.frame(
    prior = sprintf("Gamma(%g, %g)", choice$total_shape, choice$total_rate),
    median = A$outbreak_probability_median,
    lower = A$outbreak_probability_lower,
    upper = A$outbreak_probability_upper,
    subcritical_fraction = mean(draws$R_ref_draws <= 1)
  )
}))
print(prior_sensitivity, digits = 3, row.names = FALSE)
#>          prior median lower upper subcritical_fraction
#>  Gamma(2, 1.6)  0.436     0 0.795               0.1010
#>  Gamma(4, 3.2)  0.416     0 0.773               0.0870
#>  Gamma(8, 6.4)  0.386     0 0.741               0.0765
```

The A medians range from 0.386 to 0.436. Across these priors, the 95%
intervals still reach zero and remain wide. Similar central estimates do
not imply precise conclusions. Prior choice should be justified using
relevant epidemiological knowledge and revisited in sparse datasets.

## Structural zeros

An **observed zero** means no transmission was recorded on an edge. A
**structural zero** means the model rules the edge out entirely. The
original A/B data have positive counts on all four edges, so this
separate synthetic sufficient-statistics example uses a genuine zero
count.

``` r

S_zero <- matrix(c(4, 0, 0, 3), 2, byrow = TRUE,
                 dimnames = list(community, community))
structural_zero <- matrix(FALSE, 2, 2,
                          dimnames = list(community, community))
structural_zero["B", "A"] <- TRUE
zero_fit <- infer_R_sufficient(
  S_zero, E = c(A = 5, B = 4),
  prior_shape = 1, prior_rate = 1.6,
  structural_zero = structural_zero
)
zero_fit$posterior_mean["B", "A"]
#> [1] 0
zero_fit$status["B", "A"]
#> [1] "structural_zero"
zero_fit$alpha_post["B", "A"]
#> [1] NA
```

This edge has posterior mean zero, status `"structural_zero"`, and no
Gamma posterior shape: it is not sampled from Gamma. The other observed
zero remains a sampling zero with a proper posterior. Such constraints
may make a matrix reducible; do not automatically calculate `R_ob` for
an unsupported reducible structure.

## Assumptions and limitations

- The likelihood uses independent Poisson directed transmission counts
  and proper, explicit, independent-entry Gamma priors.
- Source and destination links, generation labels, and the initial
  source cases must be observed under a defensible observation process.
  Incomplete contact tracing does not identify a complete matrix without
  additional missingness assumptions.
- The [negative-binomial offspring
  tutorial](https://peasantxuan.github.io/Routbreak/articles/negative-binomial.md)
  changes branching-process sensitivity, not this inference likelihood.
- Posterior draws are independent Gamma samples, not an MCMC chain.
  Inspect `posterior$diagnostics` for failed calculations and numerical
  Gamma underflows; intervals use successful draws and have finite Monte
  Carlo error.

Use
[`infer_rref()`](https://peasantxuan.github.io/Routbreak/reference/infer_rref.md)
when an externally supported, normalized mixing matrix can reasonably be
held fixed. Use
[`infer_R()`](https://peasantxuan.github.io/Routbreak/reference/infer_R.md)
when complete directed transmission observations can inform separate
matrix entries. The [comparison
article](https://peasantxuan.github.io/Routbreak/articles/inference-methods.md)
shows how the assumptions affect uncertainty.
