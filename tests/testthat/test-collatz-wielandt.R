test_that("Collatz-Wielandt brackets R_ref in supercritical irreducible Poisson systems", {
  ids <- c("North", "Central", "Coast")
  weak <- matrix(
    c(1.010, 0.085, 0.005,
      0.095, 0.950, 0.030,
      0.095, 0.040, 1.040),
    3, byrow = TRUE, dimnames = list(ids, ids)
  )
  asymmetric <- matrix(c(1.3, 0.05, 0.5, 0.8), 2,
                       byrow = TRUE,
                       dimnames = list(c("A", "B"), c("A", "B")))
  for (R in list(weak, asymmetric)) {
    expect_true(is_irreducible(R))
    rho <- r_ref(R)
    expect_gt(rho, 1)
    p <- outbreak_prob(R)
    expect_true(all(p > 0))
    rob <- r_ob(R, p)
    expect_equal(unname(rob), as.vector(crossprod(R, p)) / unname(p),
                 tolerance = 1e-10)
    expect_true(min(rob) <= rho + 1e-10)
    expect_true(rho <= max(rob) + 1e-10)
  }
  expect_equal(r_ref(weak), 1.1057743535593636, tolerance = 1e-10)
  expect_equal(unname(r_ob(weak)),
               c(1.14047155, 1.09899615, 1.08299159),
               tolerance = 1e-8)
})

test_that("equal column sums attain both Collatz-Wielandt bounds", {
  ids <- c("A", "B")
  R <- matrix(c(0.8, 0.3, 0.4, 0.9), 2, byrow = TRUE,
              dimnames = list(ids, ids))
  expect_true(is_irreducible(R))
  expect_equal(unname(colSums(R)), c(1.2, 1.2), tolerance = 1e-12)
  rob <- r_ob(R)
  rho <- r_ref(R)
  expect_equal(min(rob), rho, tolerance = 1e-8)
  expect_equal(max(rob), rho, tolerance = 1e-8)
})

test_that("supported primitive subcritical continuation gives equality", {
  ids <- c("A", "B")
  R <- matrix(c(0.4, 0.2, 0.05, 0.6), 2, byrow = TRUE,
              dimnames = list(ids, ids))
  expect_true(is_irreducible(R))
  expect_true(all(matrix_diagnostics(R)$primitive))
  rho <- r_ref(R)
  expect_lt(rho, 1)
  expect_equal(outbreak_prob(R), c(A = 0, B = 0), tolerance = 0)
  rob <- r_ob(R)
  expect_equal(min(rob), rho, tolerance = 1e-12)
  expect_equal(max(rob), rho, tolerance = 1e-12)
})
