test_that("fixed-structure directed likelihood has the analytical posterior", {
  ids <- c("A", "B")
  M <- matrix(c(0.8, 0.2, 0.3, 0.7), 2, byrow = TRUE,
              dimnames = list(ids, ids))
  y <- data.frame(generation = rep(1L, 4),
                  source = c("A", "B", "A", "B"),
                  destination = c("A", "A", "B", "B"),
                  transmissions = c(12L, 4L, 3L, 16L))
  fit <- infer_rref(y, c(A = 10, B = 20), M)
  expect_s3_class(fit, "routbreak_rref_inference")
  expect_equal(r_ref(fit$M), 1, tolerance = 1e-12)
  expect_identical(fit$community, ids)
  expect_equal(fit$S, matrix(c(12, 4, 3, 16), 2, byrow = TRUE,
                             dimnames = list(ids, ids)))
  expect_equal(fit$E, c(A = 10, B = 20))
  expect_equal(fit$A, 35)
  expect_equal(fit$B, 29)
  expect_equal(fit$mle, 35 / 29)
  expect_equal(fit$posterior_shape, 36)
  expect_equal(fit$posterior_rate, 29)
  expect_equal(fit$posterior_mean, 36 / 29)
  expect_equal(fit$posterior_median, qgamma(0.5, 36, rate = 29))
  expect_equal(unname(fit$posterior_interval),
               qgamma(c(.025, .975), 36, rate = 29))

  proper <- infer_rref(y, c(A = 10, B = 20), M, prior = "gamma",
                       prior_shape = 2, prior_rate = 3)
  expect_equal(c(proper$posterior_shape, proper$posterior_rate), c(37, 32))
  expect_equal(proper$posterior_mean, 37 / 32)
  expect_equal(proper$mle, fit$mle)
})

test_that("fixed-structure validation respects IDs, zeros and exposure", {
  ids <- c("A", "B")
  M <- matrix(c(1, 0, 0, 0.5), 2, byrow = TRUE,
              dimnames = list(ids, ids))
  y <- data.frame(generation = rep(1L, 2), source = c("A", "B"),
                  destination = c("A", "B"), transmissions = c(2L, 1L))
  expect_error(infer_rref(y, c(A = 1, B = 1), 2 * M), "spectral radius one")
  expect_error(infer_rref(y, c(B = 1, A = 1), M), "in order")
  bad <- M
  colnames(bad) <- rev(ids)
  expect_error(infer_rref(y, c(A = 1, B = 1), bad))
  bad_y <- rbind(y, data.frame(generation = 1L, source = "A",
                                  destination = "B", transmissions = 1L))
  expect_error(infer_rref(bad_y, c(A = 1, B = 1), M), "M\\[i,j\\] = 0")
  expect_error(infer_rref(y, c(A = 0, B = 1), M), "zero previous-generation exposure")
  expect_error(infer_rref(y, c(A = 1, B = 1), M, prior_shape = 1),
               "Do not supply")
  expect_error(infer_rref(y, c(A = 1, B = 1), M, prior = "gamma"),
               "prior_shape")
  zeros <- transform(y, transmissions = 0L)
  expect_error(infer_rref(zeros, c(A = 0, B = 0), M), "improper posterior")
  proper <- infer_rref(zeros, c(A = 0, B = 0), M, prior = "gamma",
                       prior_shape = 2, prior_rate = 3)
  expect_true(is.na(proper$mle))
  expect_equal(proper$posterior_mean, 2 / 3)
})

test_that("one-community benchmark and scalar posterior propagation agree", {
  M <- matrix(1, 1, 1, dimnames = list("A", "A"))
  y <- data.frame(generation = 1L, source = "A", destination = "A",
                  transmissions = 5L)
  fit <- infer_rref(y, c(A = 10), M)
  expect_equal(c(fit$A, fit$B, fit$mle), c(5, 10, 0.5))
  expect_equal(c(fit$posterior_shape, fit$posterior_rate), c(6, 10))
  expect_equal(fit$posterior_mean, 0.6)
  set.seed(4)
  old_seed <- .Random.seed
  a <- estimate_rob(fit, draws = 400, seed = 2026, return_draws = TRUE)
  expect_identical(.Random.seed, old_seed)
  b <- estimate_rob(fit, draws = 400, seed = 2026, return_draws = TRUE)
  expect_identical(a$R_ref_draws, b$R_ref_draws)
  expect_equal(mean(a$R_ref_draws), 0.6, tolerance = 0.06)
  expect_equal(unname(a$R_ob_draws[, 1]), a$R_ref_draws,
               tolerance = 1e-9)
  expect_true(all(a$outbreak_probability_draws[a$R_ref_draws <= 1, 1] == 0))
  expect_equal(dim(a$matrix_draws), c(400L, 1L, 1L))
  expect_equal(a$diagnostics$failure_fraction, 0)
  expect_equal(a$diagnostics$scalar_gamma_underflows, 0)
  expect_equal(a$summary$R_ref_lower,
               unname(quantile(a$R_ref_draws, .025)))
})

test_that("scalar draws preserve fixed M and RNG absence", {
  ids <- c("A", "B")
  M <- matrix(c(.8, .2, .3, .7), 2, byrow = TRUE,
              dimnames = list(ids, ids))
  y <- data.frame(generation = 1L, source = "A", destination = "A",
                  transmissions = 10L)
  fit <- infer_rref(y, c(A = 10, B = 0), M)
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) saved_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit(if (had_seed) assign(".Random.seed", saved_seed, envir = .GlobalEnv)
          else if (exists(".Random.seed", envir = .GlobalEnv,
                          inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv),
          add = TRUE)
  if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    rm(".Random.seed", envir = .GlobalEnv)
  result <- estimate_rob(fit, draws = 20, seed = 15, return_draws = TRUE)
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  for (k in seq_along(result$R_ref_draws)) {
    expect_equal(unname(result$matrix_draws[k, , ]),
                 unname(result$R_ref_draws[k] * M),
                 tolerance = 1e-12)
  }
  expect_identical(colnames(result$R_ob_draws), ids)
  expect_identical(colnames(result$outbreak_probability_draws), ids)
  expect_equal(result$requested_draws, 20)
  expect_equal(result$successful_draws, 20)
  expect_equal(result$failed_draws, 0)
})

test_that("complete incidence uses the preceding generation and matches directed data", {
  ids <- c("A", "B")
  M <- matrix(c(.8, .2, .3, .7), 2, byrow = TRUE,
              dimnames = list(ids, ids))
  y <- data.frame(generation = c(rep(1L, 4), rep(2L, 4)),
                  source = rep(c("A", "B", "A", "B"), 2),
                  destination = rep(c("A", "A", "B", "B"), 2),
                  transmissions = c(12L, 4L, 3L, 16L, 3L, 1L, 2L, 3L))
  linked <- infer_rref(y, c(A = 10, B = 20), M)
  incidence <- data.frame(generation = rep(1:2, each = 2),
                          community = rep(ids, 2),
                          infections = c(16L, 19L, 4L, 5L))
  aggregate <- infer_rref(incidence, c(A = 10, B = 20), M,
                          data_mode = "incidence")
  expect_equal(linked$A, 44)
  expect_equal(linked$E, c(A = 26, B = 39))
  expect_equal(linked$B, 26 * 1.1 + 39 * .9)
  expect_equal(aggregate$A, linked$A)
  expect_equal(aggregate$B, linked$B)
  expect_equal(aggregate$posterior_shape, linked$posterior_shape)
  expect_equal(aggregate$posterior_rate, linked$posterior_rate)
  expect_equal(unname(aggregate$lambda[1, ]), as.vector(M %*% c(10, 20)))
  expect_equal(unname(aggregate$lambda[2, ]), as.vector(M %*% c(16, 19)))
  expect_null(aggregate$S)
  expect_error(infer_rref(incidence[-2, ], c(A = 10, B = 20), M,
                          data_mode = "incidence"), "every community")
  impossible <- incidence
  impossible$infections[1] <- 1L
  expect_error(infer_rref(impossible, c(A = 0, B = 0), M,
                          data_mode = "incidence"), "zero expected infections")
})

test_that("posterior failures and optional draws retain existing diagnostics", {
  M <- matrix(1, 1, 1, dimnames = list("A", "A"))
  y <- data.frame(generation = 1L, source = "A", destination = "A",
                  transmissions = 20L)
  fit <- infer_rref(y, c(A = 10), M, prior = "gamma",
                    prior_shape = 2, prior_rate = 1)
  expect_error(estimate_rob(fit, draws = 10, seed = 12,
                            max_iter = 1, max_fail_fraction = 0),
               "posterior draws failed")
  result <- estimate_rob(fit, draws = 50, seed = 12,
                         include_rref = FALSE, return_draws = FALSE)
  expect_null(result$matrix_draws)
  expect_null(result$R_ref_draws)
  expect_true(all(is.na(result$summary$R_ref_median)))
  expect_equal(result$diagnostics$failure_fraction, 0)
  expect_equal(result$requested_draws, result$successful_draws)
})

test_that("fixed and full likelihoods use identical directed sufficient statistics", {
  ids <- c("A", "B")
  M <- matrix(c(.8, .2, .3, .7), 2, byrow = TRUE,
              dimnames = list(ids, ids))
  y <- data.frame(generation = rep(1L, 4),
                  source = c("A", "B", "A", "B"),
                  destination = c("A", "A", "B", "B"),
                  transmissions = c(12L, 4L, 3L, 16L))
  fixed <- infer_rref(y, c(A = 10, B = 20), M)
  full <- infer_R(y, c(A = 10, B = 20),
                  prior_shape = 1, prior_rate = 1.6)
  expect_equal(fixed$S, full$S)
  expect_equal(fixed$E, full$E)
  expect_equal(full$mle, sweep(fixed$S, 2, fixed$E, `/`))
  expect_equal(fixed$mle, sum(full$S) / sum(full$E * colSums(M)))
  expect_false(inherits(full, "routbreak_rref_inference"))
})

test_that("both inference strategies recover an informative synthetic benchmark", {
  ids <- c("A", "B")
  M <- matrix(c(.8, .2, .3, .7), 2, byrow = TRUE,
              dimnames = list(ids, ids))
  r_true <- 1.5
  initial <- c(A = 1000L, B = 1000L)
  S <- round(sweep(r_true * M, 2, initial, `*`))
  y <- data.frame(generation = 1L,
                  source = rep(ids, each = 2),
                  destination = rep(ids, 2),
                  transmissions = as.vector(S))
  fixed <- infer_rref(y, initial, M)
  full <- infer_R(y, initial, prior_shape = 1, prior_rate = 1.6)
  expect_equal(fixed$mle, r_true, tolerance = 0.01)
  expect_equal(r_ref(full$mle), r_true, tolerance = 0.01)
  expect_equal(full$mle, r_true * M, tolerance = 0.01,
               ignore_attr = TRUE)
  fixed_risk <- estimate_rob(fixed, draws = 100, seed = 41)
  full_risk <- estimate_rob(full, draws = 100, seed = 41)
  expect_equal(fixed_risk$summary$R_ref_median[1], r_true,
               tolerance = 0.1)
  expect_equal(full_risk$summary$R_ref_median[1], r_true,
               tolerance = 0.1)
  expect_equal(fixed_risk$diagnostics$failure_fraction, 0)
  expect_equal(full_risk$diagnostics$failure_fraction, 0)
})
