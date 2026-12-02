# Fixed-structure scalar inference ---------------------------------------

.incidence_data_stats <- function(data, initial_cases, M) {
  required <- c("generation", "community", "infections")
  if (!is.data.frame(data) || !all(required %in% names(data)) || !nrow(data)) {
    stop("Incidence `data` must contain generation, community, and infections columns and at least one row.",
         call. = FALSE)
  }
  .validate_count_value(data$generation, "data$generation", allow_zero = FALSE)
  .validate_count_value(data$infections, "data$infections")
  ids <- names(initial_cases)
  if (!is.character(data$community) || anyNA(data$community) ||
      any(data$community == "") || any(!data$community %in% ids)) {
    stop("Incidence communities must match `initial_cases` identifiers.",
         call. = FALSE)
  }
  generation <- as.integer(data$generation)
  T_max <- max(generation)
  if (anyDuplicated(paste(generation, data$community, sep = "\r"))) {
    stop("Incidence data contain duplicate generation-community rows.",
         call. = FALSE)
  }
  if (nrow(data) != T_max * length(ids)) {
    stop("Incidence data must contain every community in every generation from 1 through the last generation, including observed zeros.",
         call. = FALSE)
  }
  infections <- matrix(0, T_max + 1L, length(ids),
                       dimnames = list(generation = as.character(0:T_max),
                                       community = ids))
  infections[1L, ] <- as.numeric(initial_cases)
  for (row in seq_len(nrow(data))) {
    infections[generation[row] + 1L, data$community[row]] <-
      data$infections[row]
  }
  lambda <- matrix(0, T_max, length(ids),
                   dimnames = list(generation = as.character(seq_len(T_max)),
                                   destination = ids))
  for (t in seq_len(T_max)) {
    lambda[t, ] <- as.vector(M %*% infections[t, ])
  }
  if (any(infections[-1L, , drop = FALSE] > 0 & lambda == 0)) {
    stop("Positive incidence is incompatible with zero expected infections under `M` and the preceding generation; check importations and generation indexing.",
         call. = FALSE)
  }
  list(A = sum(infections[-1L, , drop = FALSE]), B = sum(lambda),
       infections = infections, lambda = lambda)
}

#' Infer the reference reproduction ratio with fixed mixing structure
#'
#' Fits a scalar transmission intensity `r` with `R = r * M`, where `M` has
#' spectral radius one. Rows of `M` are infection destinations and columns
#' are infectious sources. The structure is treated as known; only `r` is
#' inferred. This implements the fixed-structure parametrization used for the
#' Canadian analysis of Wang and Valdano (2026), without requiring Stan or
#' the original restricted contact matrix.
#'
#' @details For `data_mode = "transmissions"`, directed counts give sufficient
#' statistics `S[i,j]` and previous-generation source exposure `E[j]`, using
#' the same indexing as [infer_R()]. The conditional Poisson likelihood is
#' proportional to `r^A * exp(-B*r)`, with `A = sum(S)` and
#' `B = sum(E * colSums(M))`. Positive counts where `M[i,j] = 0` are rejected.
#'
#' For `data_mode = "incidence"`, `data` must contain complete generation-wise
#' community incidence, including zero counts. Generation zero is supplied by
#' `initial_cases`. With `lambda[t,i] = sum_j M[i,j] * I[t-1,j]`, the
#' conditional Poisson model gives `A = sum(I[t,i])` and
#' `B = sum(lambda[t,i])` over observed generations. This mode assumes
#' complete generation counts and no unmodelled importations. Arbitrary
#' reporting weeks or cumulative totals are not infection generations.
#' The two data modes need not describe the same observation process.
#'
#' A proper shape-rate `Gamma(a,b)` prior yields a `Gamma(a+A,b+B)` posterior.
#' `prior = "flat"` uses the paper's improper constant density on positive
#' `r`; its posterior is `Gamma(A+1,B)` only when `B > 0`. The flat prior is
#' not itself a proper Gamma distribution. The scalar MLE is `A/B` when
#' `B > 0`, which differs from the posterior mean.
#'
#' @param data For directed mode, a data frame with `generation`, `source`,
#'   `destination`, `transmissions`, as in [infer_R()]. For incidence mode, a
#'   data frame with `generation`, `community`, `infections`; one row per
#'   community and positive integer generation, with all generations present.
#' @param initial_cases Named, nonnegative integer generation-zero counts in
#'   exactly the row and column order of `M`.
#' @param M Fixed finite nonnegative numeric destination-by-source matrix with
#'   identical ordered row and column identifiers and spectral radius one.
#'   It specifies relative structure, not overall transmission intensity.
#' @param prior Either `"flat"` (positive improper flat prior) or `"gamma"`
#'   (proper Gamma prior).
#' @param prior_shape,prior_rate Positive finite scalar shape and rate when
#'   `prior = "gamma"`; leave both `NULL` for `"flat"`.
#' @param data_mode `"transmissions"` or `"incidence"`.
#' @param level Credible interval level strictly between zero and one.
#' @return A `routbreak_rref_inference` object containing `M`, community IDs,
#'   `A`, `B`, available directed statistics `S` and `E`, prior specification,
#'   posterior shape and rate, posterior mean, median, credible interval,
#'   scalar MLE, generation diagnostics, and the original call. Use
#'   [estimate_rob()] to propagate its posterior to outbreak risk.
#' @examples
#' ids <- c("A", "B")
#' M <- matrix(c(0.9, 0.1, 0.2, 0.8), 2, byrow = TRUE,
#'             dimnames = list(ids, ids))
#' M <- scale_to_rref(M, 1)
#' y <- data.frame(generation = rep(1L, 4),
#'                 source = c("A", "B", "A", "B"),
#'                 destination = c("A", "A", "B", "B"),
#'                 transmissions = c(9L, 2L, 1L, 8L))
#' fit <- infer_rref(y, c(A = 10, B = 10), M)
#' fit$mle
#' fit$posterior_interval
#' @seealso [infer_R()], [estimate_rob()]
#' @importFrom stats qgamma
#' @export
infer_rref <- function(data, initial_cases, M, prior = c("flat", "gamma"),
                       prior_shape = NULL, prior_rate = NULL,
                       data_mode = c("transmissions", "incidence"),
                       level = 0.95) {
  .validate_R(M, require_ids = TRUE)
  ids <- rownames(M)
  rho <- r_ref(M)
  if (abs(rho - 1) > 1e-8) {
    stop("`M` must have spectral radius one; normalize it explicitly with `scale_to_rref(M, 1)`.",
         call. = FALSE)
  }
  .validate_named_counts(initial_cases, "initial_cases")
  if (!identical(names(initial_cases), ids)) {
    stop("`initial_cases` names must match the row and column identifiers of `M` in order.",
         call. = FALSE)
  }
  data_mode <- match.arg(data_mode)
  prior <- match.arg(prior)
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1) {
    stop("`level` must be a finite numeric scalar strictly between zero and one.",
         call. = FALSE)
  }
  if (prior == "flat") {
    if (!is.null(prior_shape) || !is.null(prior_rate)) {
      stop("Do not supply Gamma parameters with the positive-flat prior.",
           call. = FALSE)
    }
  } else {
    .validate_positive_scalar(prior_shape, "prior_shape")
    .validate_positive_scalar(prior_rate, "prior_rate")
  }

  if (data_mode == "transmissions") {
    stats <- .transmission_data_stats(data, initial_cases)
    if (any(stats$S[M == 0] > 0)) {
      stop("Positive transmissions on an edge with `M[i,j] = 0` are incompatible with the fixed mixing structure.",
           call. = FALSE)
    }
    A <- sum(stats$S)
    B <- sum(stats$E * colSums(M))
  } else {
    stats <- .incidence_data_stats(data, initial_cases, M)
    A <- stats$A
    B <- stats$B
  }
  if (!is.finite(A) || !is.finite(B) || B < 0) {
    stop("Sufficient statistics overflowed or are invalid.", call. = FALSE)
  }
  if (prior == "flat" && B == 0) {
    stop("The positive-flat prior gives an improper posterior with zero transmission exposure (`B = 0`).",
         call. = FALSE)
  }
  shape <- if (prior == "flat") A + 1 else prior_shape + A
  rate <- if (prior == "flat") B else prior_rate + B
  if (!is.finite(shape) || !is.finite(rate) || shape <= 0 || rate <= 0) {
    stop("Posterior Gamma parameters are not finite and positive.",
         call. = FALSE)
  }
  alpha <- (1 - level) / 2
  interval <- stats::qgamma(c(alpha, 1 - alpha), shape = shape, rate = rate)
  names(interval) <- c("lower", "upper")
  structure(list(
    call = match.call(),
    model = "fixed-structure conditional Poisson transmission, R = r * M",
    data_mode = data_mode,
    community = ids,
    M = M,
    S = if (data_mode == "transmissions") stats$S else NULL,
    E = if (data_mode == "transmissions") stats$E else NULL,
    initial_cases = initial_cases,
    infections_by_generation = stats$infections,
    Y = if (data_mode == "transmissions") stats$Y else NULL,
    lambda = if (data_mode == "incidence") stats$lambda else NULL,
    A = A,
    B = B,
    prior = list(type = prior, shape = if (prior == "gamma") prior_shape else NULL,
                 rate = if (prior == "gamma") prior_rate else NULL),
    posterior_shape = shape,
    posterior_rate = rate,
    posterior_mean = shape / rate,
    posterior_median = stats::qgamma(0.5, shape = shape, rate = rate),
    posterior_interval = interval,
    level = level,
    mle = if (B > 0) A / B else NA_real_
  ), class = "routbreak_rref_inference")
}
