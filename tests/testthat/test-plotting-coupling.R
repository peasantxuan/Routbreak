city_matrix <- function() {
  ids <- c("North", "Central", "Coast")
  matrix(c(1.010, 0.085, 0.005,
           0.095, 0.950, 0.030,
           0.095, 0.040, 1.040), 3, byrow = TRUE,
         dimnames = list(ids, ids))
}

with_test_pdf <- function(code) {
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  on.exit({
    grDevices::dev.off()
    unlink(path)
  }, add = TRUE)
  force(code)
}

test_that("risk tables retain ordinary data frame behavior", {
  risk <- rob_table(city_matrix())
  expect_s3_class(risk, "routbreak_table")
  expect_true(is.data.frame(risk))
  expect_true(is.data.frame(as.data.frame(risk)))
  expect_identical(names(risk), c("community", "outbreak_probability",
                                  "R_ob", "R_local", "R_total", "R_ref"))
  expect_identical(risk$community, c("North", "Central", "Coast"))
  expect_equal(risk[, "R_local"], c(1.01, 0.95, 1.04))
  expect_equal(risk$R_ob, as.data.frame(risk)$R_ob)
  expect_equal(risk$outbreak_probability, outbreak_prob(city_matrix()),
               ignore_attr = TRUE)
})

test_that("risk plots dispatch and restore graphics state", {
  risk <- rob_table(city_matrix())
  with_test_pdf({
    old <- graphics::par(c("mar", "mfrow", "xpd"))
    expect_identical(plot(risk, type = "probability"), risk)
    expect_equal(graphics::par(c("mar", "mfrow", "xpd")), old)
    expect_identical(plot(risk, type = "ratios"), risk)
    expect_equal(graphics::par(c("mar", "mfrow", "xpd")), old)
    expect_error(plot(risk, type = "unknown"), "arg")
    bad <- risk
    bad$outbreak_probability[1] <- NA_real_
    expect_error(plot(bad), "finite")
    bad <- risk
    bad$R_ref[1] <- Inf
    expect_error(plot(bad, type = "ratios"), "finite")
    zero_probability <- risk
    zero_probability$outbreak_probability[] <- 0
    expect_silent(plot(zero_probability, type = "probability"))
    near_one <- risk
    near_one$outbreak_probability[] <- c(0.99, 0.98, 1)
    expect_silent(plot(near_one, type = "probability"))
    expect_error(plot(risk, type = "ratios", ylim = c(0, 1)),
                 "cannot override")
    expect_equal(graphics::par(c("mar", "mfrow", "xpd")), old)
  })
  with_test_pdf({
    one <- rob_table(matrix(1.5, 1, 1,
                            dimnames = list("A", "A")))
    expect_silent(plot(one, type = "probability"))
    expect_silent(plot(one, type = "ratios"))
  })
})

test_that("posterior plots use stored intervals and restore graphics state", {
  ids <- c("A", "B")
  S <- matrix(c(12, 4, 3, 16), 2, byrow = TRUE,
              dimnames = list(ids, ids))
  fit <- infer_R_sufficient(S, c(A = 10, B = 20),
                            prior_shape = 1, prior_rate = 1.6)
  posterior <- estimate_rob(fit, draws = 30, seed = 21, level = 0.90)
  with_test_pdf({
    old <- graphics::par(c("mar", "mfrow", "xpd"))
    expect_identical(plot(posterior, type = "R_ob"), posterior)
    expect_equal(graphics::par(c("mar", "mfrow", "xpd")), old)
    expect_identical(plot(posterior, type = "probability"), posterior)
    expect_equal(graphics::par(c("mar", "mfrow", "xpd")), old)
    expect_error(plot(posterior, type = "unknown"), "arg")
    bad <- posterior
    bad$summary$R_ob_upper[1] <- NA_real_
    expect_error(plot(bad, type = "R_ob"), "finite")
    bad <- posterior
    bad$summary$outbreak_probability_upper[1] <- 1.1
    expect_error(plot(bad, type = "probability"), "finite")
  })
  with_test_pdf({
    one <- infer_R_sufficient(matrix(12, 1, 1, dimnames = list("A", "A")),
                              c(A = 10), prior_shape = 1, prior_rate = 1)
    estimate <- estimate_rob(one, draws = 20, seed = 3)
    expect_silent(plot(estimate, type = "R_ob"))
    expect_silent(plot(estimate, type = "probability"))
  })
})

test_that("coupling scaling changes only off-diagonal transmission", {
  R <- city_matrix()
  original <- R
  expect_identical(scale_coupling(R, 1), R)
  half <- scale_coupling(R, 0.5)
  none <- scale_coupling(R, 0)
  off <- row(R) != col(R)
  expect_identical(diag(half), diag(R))
  expect_equal(half[off], R[off] / 2, tolerance = 0)
  expect_true(all(none[off] == 0))
  expect_identical(diag(none), diag(R))
  expect_identical(dimnames(half), dimnames(R))
  expect_identical(R, original)
  expect_lt(r_ref(half), r_ref(R))
  expect_equal(r_ref(none), max(diag(R)), tolerance = 1e-12)
  expect_equal(rob_table(none)$R_ob, unname(diag(R)), tolerance = 1e-12)

  one <- matrix(1.5, 1, 1, dimnames = list("A", "A"))
  expect_identical(scale_coupling(one, 0), one)
  zero <- matrix(c(1, 0, 0.2, 1), 2,
                 dimnames = list(c("A", "B"), c("A", "B")))
  expect_identical(scale_coupling(zero, 0.5)[2, 1], 0)
})

test_that("coupling factors and matrices are validated", {
  R <- city_matrix()
  for (factor in list(-0.1, 1.1, NA_real_, Inf, "0.5", c(0.2, 0.4))) {
    expect_error(scale_coupling(R, factor), "factor")
  }
  expect_error(scale_coupling(matrix(c(1, -1, 0, 1), 2), 0.5),
               "nonnegative")
})
