# Two approaches to estimating outbreak risk

## The question

What can early transmission data tell us about the probability that an
introduction causes a sustained epidemic? Routbreak offers two Poisson
inference strategies. When a reliable relative mixing structure $`M`$ is
available,
[`infer_rref()`](https://peasantxuan.github.io/Routbreak/reference/infer_rref.md)
fixes that structure and estimates one intensity $`r=R_{\mathrm{ref}}`$
in $`R=rM`$. When source-to-destination transmissions are observed,
[`infer_R()`](https://peasantxuan.github.io/Routbreak/reference/infer_R.md)
instead estimates each matrix entry. Both can feed
[`estimate_rob()`](https://peasantxuan.github.io/Routbreak/reference/estimate_rob.md)
to propagate posterior uncertainty to outbreak probability and
$`R_{\mathrm{ob}}`$.

We compare them on **the same synthetic transmission records**. This is
a teaching example, not a reconstruction of the paper’s Canadian
results.

## One synthetic epidemic, two analyses

The following North/Central/Coast matrix specifies relative transmission
structure *before* generating observations. Rows are infection
destinations; columns are infectious sources. We normalize it to
spectral radius one and choose $`r_{\mathrm{true}}=1.35`$ solely to
generate synthetic data. We do not estimate $`M`$ from those data.

``` r

community <- c("North", "Central", "Coast")
template <- matrix(
  c(1.010, 0.085, 0.005,
    0.095, 0.950, 0.030,
    0.095, 0.040, 1.040),
  nrow = 3, byrow = TRUE,
  dimnames = list(destination = community, source = community)
)
M <- scale_to_rref(template, target = 1)
r_true <- 1.35
R_true <- r_true * M
r_ref(M)
#> [1] 1
```

Forty infectious people in each city form generation zero. In each of
three subsequent generations, every destination-by-source count is drawn
from a Poisson distribution with mean
`previous[source] * R_true[destination, source]`. We retain observed
zero counts as rows. These records are complete by design; real contact
tracing may not be.

``` r

initial_cases <- c(North = 40L, Central = 40L, Coast = 40L)
set.seed(2026)
previous <- initial_cases
generations <- vector("list", 3)
for (t in seq_len(3)) {
  Y <- matrix(0L, 3, 3, dimnames = list(community, community))
  for (source in community) {
    for (destination in community) {
      Y[destination, source] <- rpois(
        1, previous[source] * R_true[destination, source]
      )
    }
  }
  generations[[t]] <- data.frame(
    generation = t,
    source = rep(community, each = 3),
    destination = rep(community, times = 3),
    transmissions = as.vector(Y)
  )
  previous <- rowSums(Y)
}
transmissions <- do.call(rbind, generations)
c(generations = length(generations),
  observed_transmissions = sum(transmissions$transmissions))
#>            generations observed_transmissions 
#>                      3                    592
```

## Method 1: fix the mixing structure

Under $`R=rM`$, directed count $`S_{ij}`$ has conditional mean
$`E_jrM_{ij}`$, where $`E_j`$ counts infectious source-$`j`$ people in
preceding generations. The likelihood for $`r`$ is proportional to
$`r^A\exp(-Br)`$, with $`A=\sum_{ij}S_{ij}`$ and
$`B=\sum_j E_j\sum_iM_{ij}`$. The paper’s positive-flat prior gives the
proper posterior $`r\mid\text{data}\sim\operatorname{Gamma}(A+1,B)`$
when $`B>0`$. The prior itself is improper. A proper Gamma prior is also
available.

``` r

fit_fixed <- infer_rref(
  transmissions, initial_cases, M, prior = "flat"
)
c(events = fit_fixed$A, exposure = fit_fixed$B,
  mle = fit_fixed$mle, posterior_mean = fit_fixed$posterior_mean)
#>         events       exposure            mle posterior_mean 
#>     592.000000     473.559545       1.250107       1.252218
fit_fixed$posterior_interval
#>    lower    upper 
#> 1.153447 1.354990
```

The MLE is $`A/B`$; the posterior mean is $`(A+1)/B`$. These are
distinct estimands. The fixed structure is an assumption, so its
relatively narrow uncertainty does not establish that the assumed mixing
pattern is correct.

## Method 3: estimate every matrix entry

[`infer_R()`](https://peasantxuan.github.io/Routbreak/reference/infer_R.md)
uses the same directed records and previous-generation exposure, but
fits each $`R_{ij}`$ separately. We specify a proper, independent Gamma
prior. For each source, the prior column total is
$`\operatorname{Gamma}(2,1.6)`$ in shape-rate form, with mean 1.25;
equal allocation across three destinations gives each edge shape $`2/3`$
and the same rate 1.6. This is an illustrative scientific choice, not
the paper’s improper-flat sampling convention.

``` r

prior_shape <- matrix(2 / 3, 3, 3,
                      dimnames = list(community, community))
prior_rate <- matrix(1.6, 3, 3,
                     dimnames = list(community, community))
fit_full <- infer_R(
  transmissions, initial_cases,
  prior_shape = prior_shape, prior_rate = prior_rate
)
round(fit_full$mle, 3)
#>         North Central Coast
#> North   1.231   0.085 0.000
#> Central 0.116   0.880 0.023
#> Coast   0.092   0.026 1.260
```

The full model can revise each relative transmission link, but needs
data on each directed edge. A zero observed count is still a sampled
edge unless a structural zero is explicitly declared. Both analyses
condition on their observation model; missing transmission links are not
automatically zeros.

## Propagate both posteriors to outbreak risk

For each fixed-structure draw,
[`estimate_rob()`](https://peasantxuan.github.io/Routbreak/reference/estimate_rob.md)
samples **one scalar** $`r`$ and evaluates $`rM`$. For each full-matrix
draw, it samples the independent matrix entries. Both use the same
Poisson branching-process calculations, 95% credible interval level, and
2,000 draws. Numerical failures are recorded rather than silently
removed.

``` r

risk_fixed <- estimate_rob(fit_fixed, draws = 2000, seed = 2027,
                           level = 0.95, return_draws = TRUE)
risk_full <- estimate_rob(fit_full, draws = 2000, seed = 2028,
                          level = 0.95, return_draws = TRUE)
```

| method  | R_ref_median | R_ref_lower | R_ref_upper | failure_fraction |
|:--------|-------------:|------------:|------------:|-----------------:|
| Fixed M |        1.251 |       1.153 |       1.356 |                0 |
| Full R  |        1.311 |       1.187 |       1.455 |                0 |

The table below gives city-specific posterior medians and credible
limits for outbreak probability and $`R_{\mathrm{ob}}`$. These are
conditional on the respective structure and prior, not frequentist
confidence intervals.

| Method | Community | Outbreak probability: median \[95% interval\] | R_ob: median \[95% interval\] |
|:---|:---|:---|:---|
| Fixed M | North | 0.436 \[0.311, 0.537\] | 1.313 \[1.198, 1.433\] |
| Fixed M | Central | 0.355 \[0.239, 0.456\] | 1.235 \[1.143, 1.335\] |
| Fixed M | Coast | 0.337 \[0.216, 0.442\] | 1.220 \[1.126, 1.320\] |
| Full R | North | 0.475 \[0.338, 0.594\] | 1.356 \[1.221, 1.517\] |
| Full R | Central | 0.215 \[0.111, 0.358\] | 1.126 \[1.060, 1.238\] |
| Full R | Coast | 0.394 \[0.217, 0.543\] | 1.271 \[1.127, 1.442\] |

![Posterior outbreak reproduction ratios by introduction city. Points
are medians; bars are 95% credible intervals under each
model.](inference-methods_files/figure-html/comparison-figure-1.png)

Posterior outbreak reproduction ratios by introduction city. Points are
medians; bars are 95% credible intervals under each model.

The fixed model pools information into one parameter and can be more
precise with fewer data. The full model allows observed links to alter
the spatial pattern, at the cost of more parameters and potentially
wider intervals. An incorrect fixed $`M`$ can yield narrow but biased
intervals; the full model is not automatically unbiased either. Neither
model recovers unobserved pathways without additional assumptions.

## When only generation incidence is available

Fixed $`M`$ also permits inference from complete generation-specific
incidence, provided generations are genuine infection generations and
there are no unmodelled importations. This is a **different conditional
observation mode**:
$`I_{ti}\mid I_{t-1},r\sim\operatorname{Poisson}(r\sum_jM_{ij}I_{t-1,j})`$.
It does not identify separate source-to-destination matrix entries.

``` r

incidence <- aggregate(transmissions$transmissions,
                       by = list(generation = transmissions$generation,
                                 community = transmissions$destination),
                       FUN = sum)
names(incidence)[3] <- "infections"
fit_incidence <- infer_rref(
  incidence, initial_cases, M,
  data_mode = "incidence", prior = "flat"
)
stopifnot(isTRUE(all.equal(fit_incidence$A, fit_fixed$A)),
          isTRUE(all.equal(fit_incidence$B, fit_fixed$B)))
```

This equality holds here because the synthetic directed records are
complete and every infection has exactly one recorded source. It need
not hold for partial contact tracing, imported cases, or ordinary weekly
case reports.

## Choosing an approach

Use
[`infer_rref()`](https://peasantxuan.github.io/Routbreak/reference/infer_rref.md)
if a normalized $`M`$ is defensible from external evidence and the goal
is to estimate one overall intensity. Use
[`infer_R()`](https://peasantxuan.github.io/Routbreak/reference/infer_R.md)
when complete directed transmission observations can inform separate
entries. Both analyses require correct generation indexing, an
appropriate observation process, and sensitivity checks for their
assumptions. For detailed guidance on the full-matrix workflow, see
[Estimating outbreak reproduction ratios from early transmission
data](https://peasantxuan.github.io/Routbreak/articles/estimating-rob.md).

The published Canadian application fixed a Meta-derived $`M`$ and used
Stan to sample the scalar posterior. This synthetic article illustrates
its **parameterization**, not its original data, contact matrix, or
numerical results. The paper’s separate full-matrix estimator has the
same Poisson likelihood and $`S/E`$ MLE; Routbreak’s
[`infer_R()`](https://peasantxuan.github.io/Routbreak/reference/infer_R.md)
asks for a proper Gamma prior, so its posterior is not identical to the
paper’s improper-flat sampling convention. See Wang and Valdano (2026),
<https://doi.org/10.1371/journal.pcbi.1014425>.
