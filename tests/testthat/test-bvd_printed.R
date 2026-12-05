# Tests of values as printed, and of their comparison in whole numbers on
# tables of counts with both margins fixed. The reference is complete
# enumeration of the tables with the margins (helper-enumeration.R), with
# kappa compared to the printed limits in whole numbers.

test_that("the interval of a printed value", {
  p <- bvd_printed("0.315")
  expect_identical(c(p$lower, p$upper), c(0.3145, 0.3155))
  expect_identical(c(p$num_lower, p$num_upper, p$den), c(3145, 3155, 10000))
  expect_identical(p$digits, 3L)
  expect_identical(c(bvd_printed("0.30")$lower, bvd_printed("0.30")$upper), c(0.295, 0.305))
  expect_identical(c(bvd_printed("53%")$lower, bvd_printed("53%")$upper), c(0.525, 0.535))
  expect_identical(c(bvd_printed("53.0%")$lower, bvd_printed("53.0%")$upper), c(0.5295, 0.5305))
  expect_identical(c(bvd_printed("-0.41")$lower, bvd_printed("-0.41")$upper), c(-0.415, -0.405))
  expect_identical(c(bvd_printed(".59")$lower, bvd_printed(".59")$upper), c(0.585, 0.595))
  expect_identical(c(bvd_printed("1")$lower, bvd_printed("1")$upper), c(0.5, 1.5))
  expect_identical(bvd_printed(0.3, digits = 2)$text, "0.30")
  expect_identical(bvd_printed("0.30", digits = 2)$upper, 0.305)
  expect_output(print(bvd_printed("0.315")), "from 0.3145 to 0.3155, both included")
})

test_that("printed values that cannot be read are refused", {
  expect_error(bvd_printed("abc"), "not a printed number")
  expect_error(bvd_printed("0.3.1"), "not a printed number")
  expect_error(bvd_printed(0.3), "does not show how many digits")
  expect_error(bvd_printed(0.3149, digits = 3), "not a value printed with 3 decimal places")
  expect_error(bvd_printed("0.30", digits = 3), "has 2 decimal places")
  expect_error(bvd_printed(c("0.1", "0.2")), "one printed value")
  expect_error(bvd_printed("0.12345678901234567"), "too many digits")
  expect_error(bvd_printed(TRUE), "as text")
})

test_that("`at` and `values` accept a printed value alone or in a list", {
  a <- bvd_bounds(winnipeg, "agreement", given = "rho", at = bvd_printed("0.59"))
  b <- bvd_bounds(winnipeg, "agreement", given = "rho", at = c(0.585, 0.595))
  expect_identical(c(a$count$stat_lower, a$count$stat_upper), c(b$count$stat_lower, b$count$stat_upper))
  expect_equal(c(a$probability$lower, a$probability$upper), c(b$probability$lower, b$probability$upper))
  expect_identical(a$conditions[[1]]$kind, "interval")
  expect_identical(a$conditions[[1]]$printed, "0.59")
  # the correlation is converted in double precision: not exact
  expect_false(a$conditions[[1]]$exact)
  z <- bvd_bounds(winnipeg, "kappa_quadratic", given = list("rho", "agreement"),
                  at = list(bvd_printed("0.59"), c(0.4, 0.45)))
  expect_identical(unname(z$count$status), c("optimal", "optimal"))
  tb <- bvd_table(winnipeg, list("agreement", "rho"), list(bvd_printed("0.31"), bvd_printed("0.59")))
  expect_identical(tb$status, "optimal")
  expect_true(sum(diag(tb$table)) / 149 >= 0.305 && sum(diag(tb$table)) / 149 <= 0.315)
  tb1 <- bvd_table(winnipeg / 149, "kappa", bvd_printed("0.2"))
  expect_equal(unname(tb1$values), 0.15, tolerance = 1e-8)          # the end nearer independence
  reg <- bvd_region(winnipeg, c("rho", "agreement"), given = "kappa", at = bvd_printed("0.21"))
  expect_identical(reg$status, "optimal")
  # the probability part alone records no exactness
  zp <- bvd_bounds(winnipeg, "agreement", given = "kappa", at = bvd_printed("0.21"), tables = "probability")
  expect_true(is.na(zp$conditions[[1]]$exact))
})

test_that("independent reference: a printed kappa compared in whole numbers equals the enumeration", {
  pc3 <- matrix(c(1, 0.5, 0, 0.5, 1, 0.5, 0, 0.5, 1), 3)    # partial credit, disagreement 0, 1/2, 1
  cases <- list(
    list(r = c(3, 2, 1), cc = c(2, 2, 2), W = diag(3), Dn = 1 - diag(3)),
    list(r = c(3, 2, 1), cc = c(1, 2, 3), W = "linear", Dn = abs(outer(1:3, 1:3, "-"))),
    list(r = c(2, 2, 2), cc = c(3, 1, 2), W = "quadratic", Dn = outer(1:3, 1:3, "-")^2),
    list(r = c(4, 1, 2), cc = c(2, 3, 2), W = pc3, Dn = 2 * (1 - pc3)),
    # whole-number weights above one: the disagreement weights are negative and E < 0
    list(r = c(2, 3), cc = c(3, 2), W = matrix(c(1, 2, 2, 1), 2), Dn = 1 - matrix(c(1, 2, 2, 1), 2)),
    list(r = c(2, 4), cc = c(2, 4), W = matrix(c(1, 2, 2, 1), 2), Dn = 1 - matrix(c(1, 2, 2, 1), 2)))
  # printed values whose limits some of these tables attain exactly (kappa 0.25 and
  # 0.5 against "0.2", "0.3", "0" and "1", for example), so the limits are tested
  texts <- c("-0.5", "-0.25", "0.0", "0.1", "0.25", "0.33", "0.5", "0.75", "1.0", "-1.5", "2.5",
             "0.2", "0.3", "0", "1", "-1")
  for (cs in cases) {
    k <- length(cs$r)
    Tm <- enum_tables_margins(cs$r, cs$cc)
    kp <- enum_kappa_parts(Tm, cs$Dn)
    agree <- enum_agree(Tm, k)
    m <- bvd_margins(cs$r, cs$cc)
    for (tx in texts) {
      pr <- bvd_printed(tx)
      inside <- enum_in_printed(kp, pr$num_lower, pr$num_upper, pr$den)
      b <- bvd_bounds(m, "agreement", given = bvd_kappa(cs$W), at = pr, tables = "count")
      expect_true(b$conditions[[1]]$exact)
      if (any(inside)) {
        expect_identical(c(b$count$stat_lower, b$count$stat_upper), range(agree[inside]))
        at <- bvd_attainable(m, "agreement", given = bvd_kappa(cs$W), at = pr)
        expect_identical(sort(at$values$stat[at$values$status == "attained"]), sort(unique(agree[inside])))
      } else {
        expect_identical(unname(b$count$status), c("infeasible", "infeasible"))
      }
    }
  }
})

test_that("independent reference: the two off-diagonal subjects have kappa -1, outside '0.0'", {
  # one subject in each off-diagonal cell: n = E = S = 2 and kappa = (E - n S) / E = -1
  m <- bvd_margins(c(1, 1), c(1, 1))
  for (W in list(diag(2), 2 - diag(2))) {
    b <- bvd_bounds(m, "agreement", given = bvd_kappa(W), at = bvd_printed("0.0"))
    expect_identical(unname(b$count$status), c("infeasible", "infeasible"))
    expect_identical(unname(b$probability$status), c("optimal", "optimal"))
  }
})

test_that("a printed agreement is compared in whole numbers", {
  # 0.30 of 149 subjects: between 0.295 * 149 = 43.955 and 0.305 * 149 = 45.445
  b <- bvd_bounds(winnipeg, "kappa", given = "agreement", at = bvd_printed("0.30"))
  expect_true(b$conditions[[1]]$exact)
  expect_identical(b$conditions[[1]]$imposed_stat, c(44, 45))
  # "30%" is the same interval; "30.0%" is 0.2995 to 0.3005 of 149, which holds no whole number
  b <- bvd_bounds(winnipeg, "kappa", given = "agreement", at = bvd_printed("30%"))
  expect_identical(b$conditions[[1]]$imposed_stat, c(44, 45))
  b <- bvd_bounds(winnipeg, "kappa", given = "agreement", at = bvd_printed("30.0%"))
  expect_identical(unname(b$count$status), c("infeasible", "infeasible"))
})

test_that("the published partial-credit kappa of the Winnipeg table, as printed", {
  W <- matrix(c(1, 0.5, 0.25, 0)[abs(outer(1:4, 1:4, "-")) + 1], 4, 4)
  b <- bvd_bounds(winnipeg, "agreement", given = bvd_kappa(W), at = bvd_printed("0.315"))
  expect_true(b$conditions[[1]]$exact)
  expect_identical(b$conditions[[1]]$imposed_stat, c(195, 195))   # quarter units of disagreement
  expect_identical(c(b$count$stat_lower, b$count$stat_upper), c(52, 90))
  expect_equal(unname(b$conditions[[1]]$held_count), rep(bvd_value(winnipeg, bvd_kappa(W)), 2), tolerance = 1e-12)
})

test_that("counts too large for exact arithmetic fall back to the conversion in double precision", {
  m <- bvd_margins(c(6e7, 4e7), c(5e7, 5e7))
  b <- bvd_bounds(m, "agreement", given = "kappa", at = bvd_printed("0.10"))
  expect_false(b$conditions[[1]]$exact)
  expect_identical(unname(b$count$status), c("optimal", "optimal"))
  expect_true(all(b$conditions[[1]]$held_count >= 0.095 - 1e-12 & b$conditions[[1]]$held_count <= 0.105 + 1e-12))
})

test_that("regression: disagreement weights 2^-52 give Cohen's kappa, so '-1.00' is feasible for two subjects", {
  # Margins (1, 1) and (1, 1): two tables. Off-diagonal weights 1 - 2^-52 give
  # disagreement weights u = 2^-52 (exact). For the off-diagonal table,
  # sum(D * N) = 2u, and the expected disagreement is sum(D * r c) / n = 2u / 2,
  # so kappa = 1 - 2u / u = -1, with powers of two only; for the diagonal table
  # kappa = 1 - 0 = 1. Version 0.2.0 returned [1, 1] and "-1.00" infeasible.
  u <- 2^-52
  W <- matrix(1 - u, 2, 2); diag(W) <- 1
  expect_identical(1 - (2 * u) / ((2 * u) / 2), -1)
  m <- bvd_margins(c(1, 1), c(1, 1))
  b <- bvd_bounds(m, bvd_kappa(W), tables = "count")
  expect_identical(unname(b$count$status), c("optimal", "optimal"))
  expect_identical(c(b$count$lower, b$count$upper), c(-1, 1))
  h <- bvd_bounds(m, "agreement", given = bvd_kappa(W), at = bvd_printed("-1.00"), tables = "count")
  expect_identical(unname(h$count$status), c("optimal", "optimal"))
  expect_identical(c(h$count$stat_lower, h$count$stat_upper), c(0, 0))
  expect_true(h$conditions[[1]]$exact)
})

test_that("regression: a weight one unit below 1/2 is not a half, and no exact claim is made", {
  # Weights rows (1, 1/2 - 2^-53) and (3/4, 1); margins rows (1, 5), columns
  # (4, 2). In units of 2^-53 the disagreement weights are 2^52 + 1 and 2^51.
  # The two tables are (1, 0; 3, 2) and (0, 1; 4, 1). For the first,
  # E = 2 (2^52 + 1) + 20 * 2^51 = 24 * 2^51 + 2 and n S = 6 * 3 * 2^51, so
  # kappa = (6 * 2^51 + 2) / (24 * 2^51 + 2) = (3 * 2^51 + 1) / (12 * 2^51 + 1),
  # and 4 (3 * 2^51 + 1) - (12 * 2^51 + 1) = 3 > 0: kappa exceeds 1/4, the
  # upper limit of "0.2". For the second, n S = 6 (2^52 + 1 + 4 * 2^51) exceeds E,
  # so kappa < 0. No table has kappa in [0.15, 0.25]; version 0.2.0 said
  # exact = TRUE for the first.
  W <- matrix(c(1, 0.5 - 2^-53, 0.75, 1), 2, byrow = TRUE)
  expect_identical(1 - W[1, 2], 0.5 + 2^-53)            # exact in double precision
  expect_identical(4 * 1 - 1, 3)                        # the 2^51 terms cancel
  m <- bvd_margins(c(1, 5), c(4, 2))
  b <- bvd_bounds(m, "agreement", given = bvd_kappa(W), at = bvd_printed("0.2"), tables = "count")
  expect_false(isTRUE(b$conditions[[1]]$exact))
  if (any(b$count$status == "optimal")) {
    expect_true(all(b$conditions[[1]]$held_count > 0.25, na.rm = TRUE))
  }
})

test_that("regression: a weight of 1/3 as stored is not a third, and no exact claim is made", {
  # W3 has 1/3 as stored, t = 6004799503160661 / 2^54, so 3 t 2^54 = 2^54 - 1
  # and t = 1/3 - delta with delta = 1 / (3 * 2^54) > 0. For the table N
  # below, with the disagreement weights D1 = 1 - t (distance 1) and 1
  # (distance 2), kappa = (4 D1 - 6) / (14 D1 + 4), so kappa + 1/4 =
  # (30 D1 - 20) / (4 (14 D1 + 4)) = 30 delta / (...) > 0: kappa is above -1/4,
  # outside the interval [-0.35, -0.25] of "-0.3". With a third in place of t,
  # kappa would be -1/4 exactly. Version 0.2.0 used the third and said exact = TRUE.
  expect_identical((1 / 3) * 2^54, 6004799503160661)
  expect_identical(2^54 - 3 * 6004799503160660 - 3, 1)
  W3 <- matrix(c(1, 1 / 3, 0, 1 / 3, 1, 1 / 3, 0, 1 / 3, 1), 3)
  N <- rbind(c(0, 0, 1), c(0, 1, 0), c(1, 2, 0))
  b <- bvd_bounds(bvd_margins(rowSums(N), colSums(N)), "agreement", given = bvd_kappa(W3),
                  at = bvd_printed("-0.3"), tables = "count")
  expect_false(isTRUE(b$conditions[[1]]$exact))
})
