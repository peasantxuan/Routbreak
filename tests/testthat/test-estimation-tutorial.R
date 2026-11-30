make_tutorial_fit <- function(total_shape = 2, total_rate = 1.6,
                              multiplier = 1L) {
  ids <- c("A", "B")
  counts <- c(12L, 4L, 3L, 16L) * multiplier
  transmissions <- data.frame(
    generation = rep(1L, 4),
    source = c("A", "B", "A", "B"),
    destination = c("A", "A", "B", "B"),
    transmissions = counts
  )
  infer_R(
    transmissions, c(A = 10L, B = 20L) * multiplier,
    prior_shape = matrix(total_shape / 2, 2, 2,
                         dimnames = list(ids, ids)),
    prior_rate = matrix(total_rate, 2, 2,
                        dimnames = list(ids, ids))
  )
}

test_that("tutorial inference retains exact observed sufficient statistics", {
  fit <- make_tutorial_fit()
  expect_equal(fit$E, c(A = 10, B = 20))
  expect_equal(fit$S, matrix(c(12, 4, 3, 16), 2, byrow = TRUE,
                             dimnames = list(c("A", "B"), c("A", "B"))))
  expect_equal(fit$mle, matrix(c(1.2, 0.2, 0.3, 0.8), 2,
                                byrow = TRUE,
                                dimnames = dimnames(fit$S)))
  expect_equal(fit$posterior_mean, fit$alpha_post / fit$beta_post)
})

test_that("documented posterior and tenfold comparison use successful draws", {
  original <- estimate_rob(make_tutorial_fit(), draws = 2000,
                           seed = 2026, level = 0.95,
                           return_draws = TRUE)
  tenfold <- estimate_rob(make_tutorial_fit(multiplier = 10L), draws = 2000,
                          seed = 2027, level = 0.95,
                          return_draws = TRUE)
  A <- original$summary[original$summary$community == "A", ]
  A_10 <- tenfold$summary[tenfold$summary$community == "A", ]
  expect_equal(original$successful_draws, 2000)
  expect_equal(tenfold$successful_draws, 2000)
  expect_gt(A$outbreak_probability_median, 0)
  expect_equal(A$outbreak_probability_lower, 0)
  expect_lt(A_10$outbreak_probability_upper - A_10$outbreak_probability_lower,
            A$outbreak_probability_upper - A$outbreak_probability_lower)
  fraction <- mean(original$R_ref_draws <= 1)
  expect_gt(fraction, 0)
  expect_equal(fraction,
               mean(rowSums(original$outbreak_probability_draws == 0) == 2))
  expect_equal(tenfold$diagnostics$failure_fraction, 0)
})

test_that("prior sensitivity uses equal source-total means and reproducible draws", {
  choices <- data.frame(shape = c(2, 4, 8), rate = c(1.6, 3.2, 6.4))
  expect_equal(choices$shape / choices$rate, rep(1.25, 3))
  results <- lapply(seq_len(nrow(choices)), function(k) {
    fit <- make_tutorial_fit(choices$shape[k], choices$rate[k])
    estimate_rob(fit, draws = 200, seed = 2026, return_draws = TRUE)
  })
  repeated <- estimate_rob(make_tutorial_fit(2, 1.6), draws = 200,
                           seed = 2026, return_draws = TRUE)
  expect_equal(results[[1]]$summary, repeated$summary)
  expect_true(all(vapply(results, function(x) {
    s <- x$summary[1, ]
    is.finite(s$outbreak_probability_median) &&
      s$outbreak_probability_lower <= s$outbreak_probability_median &&
      s$outbreak_probability_median <= s$outbreak_probability_upper &&
      identical(x$diagnostics$failure_fraction, 0)
  }, logical(1))))
})

test_that("tutorial structural zero is separate from an observed zero", {
  ids <- c("A", "B")
  S <- matrix(c(4, 0, 0, 3), 2, byrow = TRUE,
              dimnames = list(ids, ids))
  zero <- matrix(FALSE, 2, 2, dimnames = list(ids, ids))
  zero["B", "A"] <- TRUE
  fit <- infer_R_sufficient(
    S, c(A = 5, B = 4),
    prior_shape = matrix(1, 2, 2, dimnames = list(ids, ids)),
    prior_rate = matrix(1.6, 2, 2, dimnames = list(ids, ids)),
    structural_zero = zero
  )
  expect_identical(fit$status["B", "A"], "structural_zero")
  expect_identical(fit$posterior_mean["B", "A"], 0)
  expect_true(is.na(fit$alpha_post["B", "A"]))
  expect_identical(fit$status["A", "B"], "identified")
  expect_gt(fit$posterior_mean["A", "B"], 0)
})
