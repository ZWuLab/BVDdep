test_that("witness: the distribution meets its targets and its margins", {
  m <- bvd_margins(winnipeg / sum(winnipeg))
  tb <- bvd_table(m, list("kappa", "rho"), c(0.4, 0.6))
  expect_identical(tb$status, "optimal")
  expect_identical(tb$type, "probability")
  expect_margins(tb$table, m)
  expect_equal(bvd_value(tb$table, "kappa"), 0.4, tolerance = 1e-8)
  expect_equal(bvd_value(tb$table, "rho"), 0.6, tolerance = 1e-8)
  expect_equal(unname(tb$values), c(0.4, 0.6), tolerance = 1e-8)
  # every cell holds at least the independence weight times the independence cell
  expect_true(all(tb$table >= tb$independence_weight * outer(m$px, m$py) - 1e-10))
  expect_true(min(tb$table) > 0)
})

test_that("independent reference: the weight equals the reciprocal form of the program", {
  # the largest lambda with P = lambda * Pi + (1 - lambda) * Q equals 1 - 1/u*, where u* is
  # the largest u such that the kernel sums pi + u * (tau - pi) are attained by some Q.
  # Along that ray the attainable u is found here from the region itself: for one target,
  # u* = (bound - pi) / (tau - pi).
  m <- bvd_margins(winnipeg / sum(winnipeg))
  b <- bvd_bounds(m, "kappa")
  for (target in c(0.1, 0.3, 0.5, -0.2)) {
    tb <- bvd_table(m, "kappa", target)
    end <- if (target > 0) b$probability$upper else b$probability$lower   # kappa is 0 at independence
    expect_equal(tb$independence_weight, 1 - target / end, tolerance = 1e-8)
  }
  # the two-target value, computed independently: 0.1925377552
  tb <- bvd_table(m, list("kappa", "rho"), c(0.4, 0.6))
  expect_equal(tb$independence_weight, 0.1925377552, tolerance = 1e-8)
})

test_that("independence itself, the boundary, and infeasible targets", {
  m <- bvd_margins(c(0.2, 0.5, 0.3), c(0.3, 0.4, 0.3))
  tb <- bvd_table(m, list("kappa", "rho"), c(0, 0))
  expect_equal(tb$independence_weight, 1)
  expect_equal(tb$table, outer(m$px, m$py), tolerance = 1e-10)
  up <- bvd_bounds(m, "kappa")$probability$upper
  tb <- bvd_table(m, "kappa", up)
  expect_identical(tb$status, "optimal")
  expect_equal(tb$independence_weight, 0, tolerance = 1e-8)
  expect_equal(bvd_value(tb$table, "kappa"), up, tolerance = 1e-8)
  tb <- bvd_table(m, "kappa", up + 0.01)
  expect_identical(tb$status, "infeasible")
  expect_null(tb$table)
  expect_output(print(tb), "None exists")
  # an interval target
  tb <- bvd_table(m, "kappa", c(0.2, 0.3))
  expect_equal(bvd_value(tb$table, "kappa"), 0.2, tolerance = 1e-8)   # the end nearer independence
})

test_that("a verified example: uniform three categories", {
  # 40% independence and 60% cyclic shift attains rho = kappa = -0.3
  m <- bvd_margins(rep(1 / 3, 3), rep(1 / 3, 3))
  tb <- bvd_table(m, list("rho", "kappa"), c(-0.3, -0.3))
  expect_identical(tb$status, "optimal")
  expect_equal(tb$independence_weight, 0.4, tolerance = 1e-8)
  expect_equal(unname(tb$values), c(-0.3, -0.3), tolerance = 1e-8)
})

test_that("count tables: a table that meets interval targets, checked exactly", {
  tb <- bvd_table(winnipeg, list("agreement", "rho"), list(c(0.30, 0.31), c(0.585, 0.595)))
  expect_identical(tb$status, "optimal")
  expect_identical(tb$type, "count")
  expect_margins(tb$table, bvd_margins(winnipeg))
  expect_identical(sum(outer(1:4, 1:4) * tb$table), 675)
  expect_true(sum(diag(tb$table)) %in% 45:46)             # 0.30 to 0.31 of 149
  expect_null(tb$independence_weight)
  # a stated value off the lattice: infeasible, with the reason
  tb <- bvd_table(winnipeg, "rho", 0.59)
  expect_identical(tb$status, "infeasible")
  expect_match(tb$notes, "not a whole number")
  # an impossible agreement count for New Orleans at the observed correlation
  b <- BVDdep:::.bind("rho", bvd_margins(new_orleans))
  tb <- bvd_table(new_orleans, list("agreement", "rho"), c(17 / 69, bvd_value(new_orleans, "rho")))
  expect_identical(tb$status, "infeasible")
  tb <- bvd_table(new_orleans, list("agreement", "rho"), c(19 / 69, bvd_value(new_orleans, "rho")))
  expect_identical(tb$status, "optimal")
  # a distribution for count margins on request
  tb <- bvd_table(winnipeg, "kappa", 0.3, tables = "probability")
  expect_identical(tb$type, "probability")
  expect_equal(sum(tb$table), 1)
})

test_that("input checks of bvd_table()", {
  m <- bvd_margins(c(0.5, 0.5), c(0.5, 0.5))
  expect_error(bvd_table(m, "kappa"), "Give the values")
  expect_error(bvd_table(m, "kappa", 0.2, tables = "count"), "needs margins of counts")
  expect_error(bvd_table(m, list("kappa", "rho"), 0.2), "2 coefficients")
})

test_that("bvd_sample() draws from the table", {
  P <- bvd_table(bvd_margins(winnipeg / sum(winnipeg)), list("kappa", "rho"), c(0.4, 0.6))
  set.seed(20261123)
  N <- bvd_sample(10000, P, as = "table")
  expect_identical(sum(N), 10000L)
  # chi-square statistic of the sample against the distribution, below the 0.999 quantile
  E <- 10000 * P$table
  chi2 <- sum((N - E)^2 / E)
  expect_true(chi2 < qchisq(0.999, df = length(E) - 1))
  # pairs, with scores
  set.seed(20261124)
  d <- bvd_sample(500, P$table, scores_x = c(0, 1, 2, 5), scores_y = c(10, 20, 30, 40))
  expect_s3_class(d, "data.frame")
  expect_identical(dim(d), c(500L, 2L))
  expect_true(all(d$x %in% c(0, 1, 2, 5)) && all(d$y %in% c(10, 20, 30, 40)))
  # the pairs are the same cells as the table of the same draw
  set.seed(7); a <- bvd_sample(300, P$table, as = "table")
  set.seed(7); b <- bvd_sample(300, P$table)
  expect_identical(as.vector(a), as.vector(table(factor(b$x, 1:4), factor(b$y, 1:4))))
  expect_identical(nrow(bvd_sample(0, P$table)), 0L)
  expect_error(bvd_sample(2.5, P$table), "whole number")
  expect_error(bvd_sample(10, bvd_table(bvd_margins(c(0.5, 0.5), c(0.5, 0.5)), "kappa", 2)), "holds no table")
  expect_error(bvd_sample(10, matrix(0, 2, 2)), "zero total")
})

test_that("independent reference: the weight of a two by two distribution in closed form", {
  # with two categories the distribution is determined by the agreement t:
  # P11 = (t - 1 + p1 + q1) / 2, and the weight is the smallest ratio of a cell to p_i q_j
  for (pq in list(c(0.5, 0.5), c(0.3, 0.4), c(0.15, 0.8))) for (t in c(0.45, 0.5, 0.6)) {
    p <- c(pq[1], 1 - pq[1]); q <- c(pq[2], 1 - pq[2])
    x <- (t - 1 + p[1] + q[1]) / 2
    P <- matrix(c(x, q[1] - x, p[1] - x, 1 - p[1] - q[1] + x), 2)
    tb <- bvd_table(bvd_margins(p, q), "agreement", t)
    if (min(P) < 0) {
      expect_identical(tb$status, "infeasible")
    } else {
      expect_equal(tb$table, P, tolerance = 1e-9, ignore_attr = TRUE)
      expect_equal(tb$independence_weight, min(1, min(P / outer(p, q))), tolerance = 1e-8)
    }
  }
})

test_that("a rare cell is not lost: the weight is zero when a cell with positive margins is empty", {
  for (e in c(1e-5, 1e-6)) {
    p <- c(1 - e, e)
    z <- bvd_table(bvd_margins(p, p), bvd_custom(matrix(c(0, 0, 0, 1), 2)), 0)
    if (z$status == "optimal") {
      expect_equal(z$independence_weight, 0)
      expect_equal(z$table[2, 2], 0)
    } else {
      expect_identical(z$status, "unresolved")
    }
  }
  # the weight reported is the weight the table has
  tb <- bvd_table(bvd_margins(winnipeg / 149), list("kappa", "rho"), c(0.4, 0.6))
  m <- tb$margins
  expect_equal(tb$independence_weight, min(tb$table / outer(m$px, m$py)), tolerance = 1e-9)
})

test_that("bvd_sample() reports the scores of the margins the table was built for", {
  m <- bvd_margins(rep(1, 3), rep(1, 3), scores_x = c(0, 1, 100), scores_y = c(0, 99, 100), type = "probability")
  tb <- bvd_table(m, "agreement", 1)
  set.seed(1)
  xy <- bvd_sample(3000, tb)
  expect_true(all(xy[, 1] %in% c(0, 1, 100)) && all(xy[, 2] %in% c(0, 99, 100)))
  expect_equal(cor(xy[, 1], xy[, 2]), bvd_value(bvd_margins(tb$table, scores_x = c(0, 1, 100), scores_y = c(0, 99, 100)), "rho"),
               tolerance = 0.02)
  expect_true(all(bvd_sample(50, tb$table)[, 1] %in% 1:3))      # a bare matrix: positions
  expect_error(bvd_sample(4, as.table(array(1, c(2, 2, 2)))), "two-way")
})
