test_that("the Frechet tables have the margins and are whole-number for counts", {
  m <- bvd_margins(winnipeg)
  f <- bvd_frechet(winnipeg)
  expect_margins(f$upper, m); expect_margins(f$lower, m)
  p <- c(0.1, 0.25, 0.65); q <- c(0.3, 0.3, 0.2, 0.2)
  f <- bvd_frechet(bvd_margins(p, q))
  expect_equal(rowSums(f$upper), p); expect_equal(colSums(f$lower), q)
})

test_that("independent reference: the tables match the Frechet-Hoeffding distribution functions", {
  # upper: H(i, j) = min(F(i), G(j)); lower: H(i, j) = max(0, F(i) + G(j) - 1)
  p <- c(0.1, 0.25, 0.65); q <- c(0.3, 0.3, 0.2, 0.2)
  f <- bvd_frechet(bvd_margins(p, q))
  cdf <- function(P) t(apply(apply(P, 2, cumsum), 1, cumsum))
  expect_equal(cdf(f$upper), outer(cumsum(p), cumsum(q), pmin))
  expect_equal(cdf(f$lower), pmax(outer(cumsum(p), cumsum(q), "+") - 1, 0))
})

test_that("a rare category keeps its mass", {
  f <- bvd_frechet(bvd_margins(c(1e-11, 1 - 1e-11), c(0.5, 0.5)))
  expect_equal(rowSums(f$upper)[1], 1e-11)
  expect_equal(rowSums(f$lower)[1], 1e-11)
})

test_that("superadditivity of the weight schemes", {
  # the three named weight schemes on 2 to 8 categories
  for (k in 2:8) {
    expect_true(bvd_superadditive("kappa_quadratic", k)$superadditive)
    expect_true(bvd_superadditive("kappa_linear", k)$superadditive)
    expect_identical(bvd_superadditive("kappa", k)$superadditive, k == 2)
    expect_true(bvd_superadditive("rho", k)$superadditive)
  }
  z <- bvd_superadditive("kappa", 4)
  expect_equal(z$min_difference, -1 / (1 - 1 / 4))     # -1 times the slope 1 / (1 - pe), pe = 1/4
  # the sign of the slope is part of the answer
  neg <- bvd_custom(function(x, y) x * y, affine = c(0, -1))
  z <- bvd_superadditive(neg, 3)
  expect_false(z$superadditive); expect_true(z$subadditive)
  # one row: nothing to check
  z <- bvd_superadditive(bvd_custom(function(x, y) x * y), bvd_margins(1, c(0.5, 0.5)))
  expect_true(z$superadditive && z$subadditive)
  expect_error(bvd_superadditive("kappa", 2.5), "whole number")
})

test_that("arithmetic that double precision cannot do is refused, not guessed", {
  # the three margins sum to one exactly, but the third is lost in the subtractions
  p <- c(2^-30 - 2^-60, 1 - 2^-30, 2^-60)
  res <- tryCatch(bvd_frechet(bvd_margins(p, p)), error = function(e) e)
  if (inherits(res, "error")) {
    expect_match(conditionMessage(res), "too rare")
  } else {
    expect_equal(rowSums(res$lower), p, tolerance = 1e-12)
  }
})

test_that("regression: the sign of a mixed difference is computed exactly, also at tol = 0", {
  # The mixed difference of this kernel is -1 exactly; subtracted by rows it is -1 and
  # by columns 0 in double precision. Version 0.1.0 gave no verdict here.
  K <- matrix(c(0, 1, 1e16, 1e16), 2)
  z <- expect_no_warning(bvd_superadditive(bvd_custom(K), 2, tol = 0))
  expect_false(z$superadditive); expect_true(z$subadditive)
  expect_identical(z$min_difference, -1)
  # an exact zero: 3 - (1e16 + 2) - 1 + 1e16 = 0, which double precision can miss
  K0 <- matrix(c(1e16, 1e16 + 2, 1, 3), 2)
  z0 <- bvd_superadditive(bvd_custom(K0), 2, tol = 0)
  expect_true(z0$superadditive && z0$subadditive)
  expect_identical(z0$min_difference, 0)
  # tol still applies to the exact values
  expect_true(bvd_superadditive(bvd_custom(K), 2, tol = 2)$superadditive)
  # entries too large for double precision: no verdict, with a warning
  expect_warning(z <- bvd_superadditive(bvd_custom(matrix(c(1e308, -1e308, -1e308, 1e308), 2)), 2), "too large")
  expect_true(is.na(z$superadditive))
})

test_that("regression: a positive tolerance is compared with the exact mixed difference", {
  # Kernel rows (-1, 0) and (2^-54, 0): the difference is 0 - 2^-54 - 0 + (-1)
  # = -1 - 2^-54 < -1, so at tol = 1 it is not superadditive (version 0.2.0
  # rounded it to -1 first and said it was).
  z <- bvd_superadditive(bvd_custom(rbind(c(-1, 0), c(2^-54, 0))), 2, tol = 1)
  expect_false(z$superadditive); expect_true(z$subadditive)
  # rows (-1, 0) and (-2^-54, 0): -1 + 2^-54 >= -1, superadditive at tol = 1
  z <- bvd_superadditive(bvd_custom(rbind(c(-1, 0), c(-2^-54, 0))), 2, tol = 1)
  expect_true(z$superadditive); expect_true(z$subadditive)
  # rows (0, -2^-120) and (-2^-53, 1): 1 - (-2^-53) - (-2^-120) + 0 =
  # 1 + 2^-53 + 2^-120 > 1, so not subadditive at tol = 1 (version 0.2.0 said it was)
  z <- bvd_superadditive(bvd_custom(rbind(c(0, -2^-120), c(-2^-53, 1))), 2, tol = 1)
  expect_true(z$superadditive); expect_false(z$subadditive)
  # an infinite tolerance accepts every kernel
  z <- bvd_superadditive(bvd_custom(rbind(c(-1, 0), c(2^-54, 0))), 2, tol = Inf)
  expect_true(z$superadditive && z$subadditive)
})
