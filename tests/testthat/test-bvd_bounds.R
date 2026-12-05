# The tests say of which kind they are: regression, independent reference,
# witness, or consistency.

test_that("regression: the bounds equal the objectives of the earlier code", {
  ref <- fixture("01-reference-objectives.rds")
  kernels <- list(absdiff = function(x, y) abs(x - y), near = function(x, y) 1 * (abs(x - y) <= 1))
  for (cs in ref$cases) {
    mg <- ref$margins[[cs$margins]]
    m <- bvd_margins(mg$px, mg$py, scores_x = mg$vx, scores_y = mg$vy)
    ms <- if (cs$measure %in% names(kernels)) bvd_custom(kernels[[cs$measure]]) else cs$measure
    b <- if (is.null(cs$row)) {
      bvd_bounds(m, ms)
    } else {
      bvd_bounds(m, ms, given = bvd_custom(function(x, y) x * y), at = cs$row)
    }
    expect_identical(unname(b$probability$status), c("optimal", "optimal"))
    expect_equal(b$probability$lower, cs$lower, tolerance = 1e-9)
    expect_equal(b$probability$upper, cs$upper, tolerance = 1e-9)
  }
})

test_that("independent reference: count bounds equal the enumeration of all tables", {
  en <- fixture("02-count-table-enumeration.rds")$small
  for (cs in en) {
    m <- bvd_margins(cs$a, cs$b)
    square <- length(cs$a) == length(cs$b)
    for (st in if (square) c("A", "L", "D", "CP") else "CP") {
      b <- bvd_bounds(m, measure_of[[st]])
      expect_identical(unname(b$count$status), c("optimal", "optimal"))
      expect_identical(c(b$count$stat_lower, b$count$stat_upper), as.numeric(range(cs$stats[, st])))
      vals <- sort(coef_from_stat(st, range(cs$stats[, st]), cs$a, cs$b))
      expect_equal(c(b$count$lower, b$count$upper), vals, tolerance = 1e-12)
      # without a side condition the distribution range has the same ends
      expect_equal(c(b$probability$lower, b$probability$upper), vals, tolerance = 1e-9)
    }
  }
})

test_that("independent reference: conditional count bounds equal the enumeration", {
  en <- fixture("02-count-table-enumeration.rds")$small
  for (cs in en[c("s3a", "s3b", "s4a", "s4b")]) {
    m <- bvd_margins(cs$a, cs$b)
    for (pair in list(c("A", "CP"), c("D", "L"), c("CP", "A"), c("L", "D"))) {
      target <- pair[1]; held <- pair[2]
      for (h in unique(cs$stats[, held])) {
        sub <- cs$stats[cs$stats[, held] == h, target]
        b <- bvd_bounds(m, measure_of[[target]], given = measure_of[[held]],
                        at = coef_from_stat(held, h, cs$a, cs$b))
        expect_identical(unname(b$count$status), c("optimal", "optimal"))
        expect_identical(c(b$count$stat_lower, b$count$stat_upper), as.numeric(range(sub)))
        # the count range lies inside the distribution range
        expect_true(b$probability$lower <= b$count$lower + 1e-9)
        expect_true(b$probability$upper >= b$count$upper - 1e-9)
      }
    }
  }
})

test_that("independent reference: a held value that no count table has is infeasible", {
  en <- fixture("02-count-table-enumeration.rds")$small$s4b
  m <- bvd_margins(en$a, en$b)
  cp <- sort(unique(en$stats[, "CP"]))
  # a value between two lattice points: infeasible for counts, feasible for distributions
  v <- mean(coef_from_stat("CP", cp[2:3], en$a, en$b))
  if (cp[3] - cp[2] == 1) {
    b <- bvd_bounds(m, "agreement", given = "rho", at = v)
    expect_identical(unname(b$count$status), c("infeasible", "infeasible"))
    expect_match(b$notes, "not a whole number")
    expect_identical(unname(b$probability$status), c("optimal", "optimal"))
  }
})

test_that("independent reference: the Landis and Koch conditional ranges", {
  lk <- fixture("02-count-table-enumeration.rds")$landis_koch
  for (nm in names(lk)) {
    b <- bvd_bounds(lk[[nm]]$table, "agreement", given = "rho")
    expect_identical(c(b$count$stat_lower, b$count$stat_upper), as.numeric(range(lk[[nm]]$attained)))
    expect_identical(b$conditions[[1]]$stat, as.numeric(lk[[nm]]$cross_product))
  }
  b <- bvd_bounds(winnipeg, "agreement", given = "rho")
  expect_identical(c(b$count$stat_lower, b$count$stat_upper), c(32, 107))
  expect_equal(b$probability$upper * 149, 108 + 1 / 3, tolerance = 1e-9)   # 108 1/3 expected agreements
  expect_equal(b$probability$lower * 149, 32, tolerance = 1e-9)
  expect_identical(b$observed_stat, 64)
})

test_that("independent reference: closed forms for exact agreement", {
  # Karelitz and Budescu (2013, eqs. 4 and 5): sum max(0, p + q - 1) and sum min(p, q)
  set.seed(20261120)
  for (k in c(2, 3, 5, 7)) for (rep in 1:5) {
    p <- rgamma(k, 1); p <- p / sum(p); q <- rgamma(k, 1); q <- q / sum(q)
    b <- bvd_bounds(bvd_margins(p, q), "agreement")
    expect_equal(b$probability$lower, sum(pmax(0, p + q - 1)), tolerance = 1e-9)
    expect_equal(b$probability$upper, sum(pmin(p, q)), tolerance = 1e-9)
  }
})

test_that("independent reference: a superadditive kernel has its bounds at the Frechet tables", {
  set.seed(20261121)
  for (rep in 1:8) {
    r <- sample(2:5, 1); k <- sample(2:5, 1)
    p <- rgamma(r, 1); p <- p / sum(p); q <- rgamma(k, 1); q <- q / sum(q)
    m <- bvd_margins(p, q, scores_x = sort(rnorm(r)), scores_y = sort(rnorm(k)))
    b <- bvd_bounds(m, "rho")
    expect_equal(b$frechet$value, c(b$probability$lower, b$probability$upper), tolerance = 1e-9)
    expect_identical(b$frechet$attains, c("lower", "upper"))
  }
  # unweighted kappa on four categories is not superadditive, and here the
  # Frechet tables attain neither end
  b <- bvd_bounds(winnipeg, "kappa")
  expect_identical(b$frechet$attains, c("neither", "neither"))
})

test_that("independent reference: the published ends of Rapallo's example", {
  rp <- fixture("03-published-examples.rds")$rapallo
  b <- bvd_bounds(rp$table, "kappa_quadratic", given = "kappa_linear")
  expect_identical(b$conditions[[1]]$stat, as.numeric(rp$L_observed))
  expect_identical(c(b$count$stat_lower, b$count$stat_upper), as.numeric(c(rp$D_min, rp$D_max)))
  expect_identical(round(c(b$count$lower, b$count$upper), 4),
                   c(rp$published$kappa_quadratic_min, rp$published$kappa_quadratic_max))
  # the printed linear kappa, taken as exact, is not a value any count table has
  b2 <- bvd_bounds(rp$table, "kappa_quadratic", given = "kappa_linear",
                   at = rp$published$kappa_linear)
  expect_identical(unname(b2$count$status), c("infeasible", "infeasible"))
  # entered as a rounded value it gives the same ends
  b3 <- bvd_bounds(rp$table, "kappa_quadratic", given = "kappa_linear",
                   at = rp$published$kappa_linear + c(-0.00005, 0.00005))
  expect_identical(c(b3$count$stat_lower, b3$count$stat_upper), as.numeric(c(rp$D_min, rp$D_max)))
})

test_that("witness: every returned table has the margins, the condition and the value", {
  for (tab in list(winnipeg, new_orleans)) {
    m <- bvd_margins(tab)
    for (tg in c("agreement", "kappa", "kappa_quadratic")) {
      b <- bvd_bounds(tab, tg, given = "rho")
      rho0 <- bvd_value(tab, "rho")
      for (end in c("lower", "upper")) {
        N <- b$count[[paste0("table_", end)]]
        expect_margins(N, m)
        expect_identical(sum(outer(1:4, 1:4) * N), sum(outer(1:4, 1:4) * tab))
        expect_equal(bvd_value(N, tg), b$count[[end]], tolerance = 1e-12)
        P <- b$probability[[paste0("table_", end)]]
        expect_margins(P, bvd_margins(m$px, m$py))
        expect_equal(bvd_value(P, "rho"), rho0, tolerance = 1e-8)
        expect_equal(bvd_value(P, tg), b$probability[[end]], tolerance = 1e-10)
      }
    }
  }
})

test_that("witness: a rectangular table with an asymmetric kernel", {
  g <- function(x, y) (x - 2 * y)^2 * (x > y) + x
  m <- bvd_margins(c(5, 7, 3), c(2, 4, 4, 5))
  b <- bvd_bounds(m, bvd_custom(g, label = "asymmetric"))
  for (end in c("lower", "upper")) {
    N <- b$count[[paste0("table_", end)]]
    expect_margins(N, m)
    expect_equal(sum(outer(1:3, 1:4, g) * N) / 15, b$count[[end]], tolerance = 1e-12)
  }
  expect_true(b$count$lower < b$count$upper)
})

test_that("a negative slope orders the two ends and their tables", {
  m <- bvd_margins(c(0.5, 0.5), c(0.5, 0.5), scores_x = 0:1, scores_y = 0:1)
  b <- bvd_bounds(m, bvd_custom(function(x, y) x * y, affine = c(0, -1)))
  expect_equal(c(b$probability$lower, b$probability$upper), c(-0.5, 0))
  expect_equal(b$probability$table_lower[2, 2], 0.5)      # all mass on agreement at the lower end
  # an interval on a coefficient with a negative slope
  neg <- bvd_custom(function(x, y) x * y, affine = c(0, -1), label = "minus E[XY]")
  pos <- bvd_custom(function(x, y) x * y, label = "E[XY]")
  m4 <- bvd_margins(winnipeg)
  b1 <- bvd_bounds(m4, "agreement", given = neg, at = c(-4.6, -4.5), tables = "probability")
  b2 <- bvd_bounds(m4, "agreement", given = pos, at = c(4.5, 4.6), tables = "probability")
  expect_equal(c(b1$probability$lower, b1$probability$upper),
               c(b2$probability$lower, b2$probability$upper), tolerance = 1e-10)
})

test_that("the three kinds of side condition differ as documented", {
  obs <- bvd_bounds(winnipeg, "agreement", given = "rho")
  val <- bvd_bounds(winnipeg, "agreement", given = "rho", at = 0.59)
  int <- bvd_bounds(winnipeg, "agreement", given = "rho", at = c(0.585, 0.595))
  expect_identical(vapply(list(obs, val, int), function(b) b$conditions[[1]]$kind, ""),
                   c("observed", "value", "interval"))
  # a correlation of exactly 0.59 needs a cross-product sum of 675.0855: no count table
  expect_identical(unname(val$count$status), c("infeasible", "infeasible"))
  expect_match(val$notes, "675.0854")
  expect_identical(unname(val$probability$status), c("optimal", "optimal"))
  # the interval admits only the sum 675, so the count answer is the observed one,
  # while the distribution range widens
  expect_identical(c(int$count$stat_lower, int$count$stat_upper), c(32, 107))
  expect_true(int$probability$lower < obs$probability$lower)
  expect_true(int$probability$upper > obs$probability$upper)
  # a one-sided condition
  one <- bvd_bounds(winnipeg, "agreement", given = "rho", at = c(0.5, Inf))
  expect_identical(one$count$stat_upper, 109)
  expect_true(one$count$stat_lower < 32)
})

test_that("the answer does not depend on how the kernel is written", {
  # the same coefficient with its kernel shifted by a large constant
  m <- bvd_margins(c(1, 1), c(1, 1))
  shifted <- bvd_custom(function(x, y) (x == y) + 1e8, affine = c(-1e8, 1))
  for (ms in list("agreement", shifted)) {
    b <- bvd_bounds(m, "kappa", given = ms, at = 0.5)
    expect_identical(unname(b$count$status), c("infeasible", "infeasible"))
    expect_identical(unname(b$probability$status), c("optimal", "optimal"))
  }
})

test_that("conditions that cannot be met are infeasible, not an error", {
  b <- bvd_bounds(winnipeg, "agreement", given = "rho", at = 0.99)
  expect_identical(unname(b$probability$status), c("infeasible", "infeasible"))
  expect_true(is.na(b$probability$lower))
  expect_output(print(b), "no such distribution")
})

test_that("several conditions, and the checks on `given` and `at`", {
  b <- bvd_bounds(winnipeg, "kappa_quadratic", given = list("rho", "agreement"))
  expect_identical(unname(b$count$status), c("optimal", "optimal"))
  expect_length(b$conditions, 2)
  # with scores 1..4 quadratic kappa is a function of rho, so it is pinned
  expect_equal(b$count$lower, b$count$upper)
  expect_equal(b$count$lower, bvd_value(winnipeg, "kappa_quadratic"))
  expect_error(bvd_bounds(winnipeg, "kappa", given = list("rho", "agreement"), at = 0.5), "2 coefficients")
  expect_error(bvd_bounds(winnipeg, "kappa", given = "rho", at = c(0.6, 0.5)), "lower limit above")
  expect_error(bvd_bounds(winnipeg, "kappa", at = 0.5), "without `given`")
  expect_error(bvd_bounds(bvd_margins(c(0.5, 0.5), c(0.5, 0.5)), "kappa", given = "rho"), "holds only margins")
  expect_error(bvd_bounds(bvd_margins(c(0.5, 0.5), c(0.5, 0.5)), "kappa", tables = "count"), "needs margins of counts")
})

test_that("a coefficient without a whole-number statistic is held within tol on count tables", {
  m <- bvd_margins(winnipeg, scores_x = c(0, 1, 2.5, 4), scores_y = c(0, 1, 2.5, 4))
  b <- bvd_bounds(m, "agreement", given = "rho")
  expect_identical(unname(b$count$status), c("optimal", "optimal"))
  expect_true(b$count$stat_lower <= 64 && b$count$stat_upper >= 64)
  for (end in c("lower", "upper")) {
    N <- b$count[[paste0("table_", end)]]
    expect_equal(bvd_value(bvd_margins(N, scores_x = c(0, 1, 2.5, 4), scores_y = c(0, 1, 2.5, 4)), "rho"),
                 bvd_value(m, "rho"), tolerance = 1e-7)
  }
})

test_that("degenerate margins", {
  # a category without subjects
  b <- bvd_bounds(bvd_margins(c(3, 0, 2), c(1, 2, 2)), "agreement")
  expect_identical(c(b$count$stat_lower, b$count$stat_upper), c(0, 3))
  # a single category on one side: one table only
  b <- bvd_bounds(bvd_margins(5, c(2, 3)), bvd_custom(function(x, y) x * y))
  expect_equal(b$count$lower, b$count$upper)
})

test_that("printing names what was fixed and the units", {
  out <- capture.output(print(bvd_bounds(winnipeg, "agreement", given = "rho")))
  expect_true(any(grepl("a table of counts, 149 subjects", out)))
  expect_true(grepl("sum of the products of the two scores: 675", gsub("\\s+", " ", paste(out, collapse = " "))))
  expect_true(any(grepl("number of agreeing subjects: 32 to 107", out)))
  expect_true(any(grepl("32 to 108.33", out)))
  # numbers are printed without padding
  expect_false(any(grepl("to  ", out)))
})

test_that("invariance: the origin and the unit of the scores do not change the answer", {
  ref <- bvd_bounds(winnipeg, "agreement", given = "rho")
  ref_rho <- bvd_bounds(winnipeg, "rho")
  for (f in list(function(s) 1e5 + s, function(s) 1e8 + s, function(s) 1e-6 * s, function(s) -3 + 0.25 * s)) {
    s <- f(1:4)
    m <- bvd_margins(winnipeg, scores_x = s, scores_y = s)
    b <- bvd_bounds(m, "agreement", given = "rho")
    expect_identical(unname(c(b$probability$status, b$count$status)), rep("optimal", 4))
    expect_identical(c(b$count$stat_lower, b$count$stat_upper), c(32, 107))
    expect_equal(c(b$probability$lower, b$probability$upper),
                 c(ref$probability$lower, ref$probability$upper), tolerance = 1e-8)
    r <- bvd_bounds(m, "rho")
    expect_equal(c(r$probability$lower, r$probability$upper, r$count$lower, r$count$upper),
                 c(ref_rho$probability$lower, ref_rho$probability$upper, ref_rho$count$lower, ref_rho$count$upper),
                 tolerance = 1e-8)
  }
  # two subjects, scores 0 and 1e-6: the correlation still runs from -1 to 1
  s <- c(0, 1e-6)
  z <- bvd_bounds(bvd_margins(diag(2), scores_x = s, scores_y = s), "rho")
  expect_equal(c(z$probability$lower, z$probability$upper, z$count$lower, z$count$upper), c(-1, 1, -1, 1))
})

test_that("invariance: constants, row and column effects, and an empty category", {
  set.seed(4711)
  K <- matrix(round(rnorm(16), 2), 4, 4)
  base <- bvd_bounds(winnipeg, bvd_custom(K), given = "kappa", at = c(0.1, 0.3))
  a <- c(5, -2, 1e6, 0.5); cc <- c(-1e4, 3, 0, 7)
  n <- 149; shift <- sum(a * rowSums(winnipeg)) / n + sum(cc * colSums(winnipeg)) / n
  moved <- bvd_bounds(winnipeg, bvd_custom(K + outer(a, cc, "+")), given = "kappa", at = c(0.1, 0.3))
  for (part in c("probability", "count")) {
    expect_identical(unname(moved[[part]]$status), c("optimal", "optimal"))
    expect_equal(moved[[part]]$lower - shift, base[[part]]$lower, tolerance = 1e-7)
    expect_equal(moved[[part]]$upper - shift, base[[part]]$upper, tolerance = 1e-7)
  }
  # the sign of a coefficient reversed: the ends exchange
  neg <- bvd_bounds(winnipeg, bvd_custom(K, affine = c(0, -1)), given = "kappa", at = c(0.1, 0.3))
  expect_equal(c(-neg$count$upper, -neg$count$lower), c(base$count$lower, base$count$upper), tolerance = 1e-9)
  # a fifth category that nobody uses, with any scores
  big <- rbind(cbind(winnipeg, 0), 0)
  m5 <- bvd_margins(big, scores_x = c(1:4, 1e7), scores_y = c(1:4, 2e7))
  b5 <- bvd_bounds(m5, "agreement", given = "rho")
  expect_identical(c(b5$count$stat_lower, b5$count$stat_upper), c(32, 107))
  expect_equal(b5$probability$upper * 149, 108 + 1 / 3, tolerance = 1e-8)
})

test_that("witness: the table given always lies within its own conditional range", {
  set.seed(99)
  for (rep in 1:12) {
    k <- sample(2:4, 1)
    N <- matrix(rpois(k * k, 3), k, k) + diag(k)
    s <- sort(runif(k, -5, 5)) * 10^sample(-3:3, 1)
    for (m in list(bvd_margins(N), bvd_margins(N, scores_x = round(s * 1e3), scores_y = 1:k),
                   bvd_margins(N, scores_x = s, scores_y = s))) {
      # The time limit is far above the default of 60 seconds for each program: with
      # scores that are not whole numbers, an integer program of a 4 by 4 table takes
      # up to about 15 seconds on a fast laptop, and on a slow or busy machine the
      # default limit would end it as "unresolved". The test is about the range, not
      # about the time.
      b <- bvd_bounds(m, "agreement", given = "rho", timeout = 600)
      expect_identical(unname(c(b$probability$status, b$count$status)), rep("optimal", 4))
      a <- sum(diag(N)) / sum(N)
      expect_true(b$count$lower <= a + 1e-9 && a <= b$count$upper + 1e-9)
      expect_true(b$probability$lower <= b$count$lower + 1e-9 && b$count$upper <= b$probability$upper + 1e-9)
      # every end's table has the correlation of the table given
      expect_equal(unname(b$count$held_lower), bvd_value(m, "rho"), tolerance = 1e-8)
      expect_equal(unname(b$probability$held_upper), bvd_value(m, "rho"), tolerance = 1e-7)
    }
  }
})

test_that("a stated value is exact on count tables, whatever the origin of the scores", {
  # two subjects: the only count tables have correlation -1 and 1
  s <- c(100000, 100001)
  m <- bvd_margins(diag(2), scores_x = s, scores_y = s)
  expect_identical(bvd_table(m, "rho", 0.25)$status, "infeasible")
  expect_identical(bvd_table(m, "rho", c(0.24, 0.26))$status, "infeasible")
  expect_identical(unname(bvd_attainable(m, "agreement", given = "rho", at = 0.25)$status), c("infeasible", "infeasible"))
  expect_identical(bvd_table(m, "rho", 1)$status, "optimal")
  g <- bvd_custom(1e9 + diag(2), c(-1e9, 1))
  expect_identical(bvd_table(diag(2), g, 0.75)$status, "infeasible")
  expect_equal(unname(bvd_table(diag(2), g, 1)$values), 1)
  # the observed correlation rounded to eight digits is not the observed correlation
  expect_identical(bvd_table(winnipeg, "rho", 0.58945643)$status, "infeasible")
  expect_identical(bvd_table(winnipeg, "rho", bvd_value(winnipeg, "rho"))$status, "optimal")
})

test_that("independent reference: a whole-number statistic that no table has", {
  # margins (1, 1) and scores 1 and 3: the two tables have cross-product sums 6 and 10,
  # so the sum 8 (correlation 0) is a whole number without a table
  m <- bvd_margins(c(1, 1), c(1, 1), scores_x = c(1, 3), scores_y = c(1, 3))
  b <- bvd_bounds(m, "agreement", given = "rho", at = 0)
  expect_identical(unname(b$count$status), c("infeasible", "infeasible"))
  expect_identical(unname(b$probability$status), c("optimal", "optimal"))
  expect_equal(c(b$probability$lower, b$probability$upper), c(0.5, 0.5))
  at <- bvd_attainable(m, "rho")
  expect_identical(at$values$status, c("attained", "not attained", "not attained", "not attained", "attained"))
  expect_identical(at$values$stat, as.numeric(6:10))
})

test_that("what is reported is what was solved", {
  # no table, so nothing to observe
  m <- bvd_margins(c(1, 1), c(1, 1))
  expect_error(bvd_bounds(m, "agreement", "rho", at = list(NULL)), "holds only margins")
  expect_error(bvd_bounds(m, "agreement", list("rho", "kappa"), at = list(0, NULL)), "must be a table|holds only margins")
  # a real-valued kernel on count tables is held within a band, and the band is reported
  g <- bvd_custom(0.1 * diag(2))
  z <- bvd_bounds(diag(2), "agreement", given = g, at = 0.100000005)
  expect_identical(unname(z$count$status), c("optimal", "optimal"))
  expect_identical(unname(z$probability$status), c("infeasible", "infeasible"))
  expect_equal(z$conditions[[1]]$imposed_band, 0.100000005 + c(-1e-8, 1e-8))
  expect_equal(unname(z$count$held_lower), 0.1)
  # an interval on a whole-number statistic reports the whole numbers imposed
  z <- bvd_bounds(winnipeg, "agreement", given = "rho", at = c(0.585, 0.595))
  expect_identical(z$conditions[[1]]$imposed_stat, c(675, 675))
  # no table at either end: no residual
  z <- bvd_bounds(diag(2), "rho", given = bvd_custom(matrix(1, 2, 2)), at = 42)
  expect_true(is.na(z$probability$residual))
})

test_that("the printed comparison with the Frechet tables says which end each attains", {
  squeeze <- function(x) gsub("\\s+", " ", paste(capture.output(print(x)), collapse = " "))
  expect_match(squeeze(bvd_bounds(diag(2), "rho", tables = "count")), "they attain the lower and the upper end")
  G <- matrix(0, 3, 3); G[1, 2] <- 1
  b <- bvd_bounds(diag(3), bvd_custom(G))
  expect_equal(b$probability$upper, 1 / 3)
  expect_identical(b$frechet$attains, c("lower", "lower"))
  expect_match(squeeze(b), "the first attains the lower end, the second attains the lower end")
  expect_match(squeeze(bvd_bounds(winnipeg, "kappa")), "neither attains an end")
  # the pointer to bvd_attainable() appears only when that function can answer
  expect_match(squeeze(bvd_bounds(winnipeg, "kappa")), "bvd_attainable")
  half <- bvd_margins(diag(2), scores_x = c(0, 0.5), scores_y = c(0, 0.5))
  expect_no_match(squeeze(bvd_bounds(half, "rho")), "bvd_attainable")
  expect_error(bvd_attainable(half, "rho"), "whole-number")
})

test_that("regression: the displayed statistic of the correlation is a whole number", {
  # with these margins version 0.1.0 returned stat_lower 26.999999999999996
  m <- bvd_margins(c(4, 3, 3), c(5, 3, 2))
  b <- bvd_bounds(m, "rho")
  for (end in c("lower", "upper")) {
    N <- b$count[[paste0("table_", end)]]
    expect_identical(b$count[[paste0("stat_", end)]] == round(b$count[[paste0("stat_", end)]]), TRUE)
  }
  expect_identical(b$count$stat_lower, sum(outer(1:3, 1:3) * b$count$table_lower))
  expect_identical(b$count$stat_lower, 27)
  # the observed and the held statistics too, also with scores at a large origin
  N0 <- matrix(c(2, 1, 1, 1, 1, 1, 1, 1, 0), 3, byrow = TRUE)
  s <- 1000 + c(0, 2, 7)
  mm <- bvd_margins(N0, scores_x = s, scores_y = s)
  bb <- bvd_bounds(mm, "agreement", given = "rho")
  expect_identical(bb$conditions[[1]]$stat, sum(outer(s, s) * N0))
  expect_identical(bvd_bounds(mm, "rho")$observed_stat, sum(outer(s, s) * N0))
})

test_that("regression: each condition records whether it is exact, and the held values", {
  # Weights without a common denominator: no permutation table has kappa in [0.195, 0.205],
  # but the band of tol admits one with 0.194999995. The condition says so.
  k <- 0.195 - 5e-9; W <- diag(3); W[1, 2] <- 6 * k / (2 + k)
  m <- bvd_margins(rep(1, 3), rep(1, 3))
  b <- bvd_bounds(m, "agreement", given = bvd_kappa(W), at = c(0.195, 0.205), tables = "count")
  cd <- b$conditions[[1]]
  expect_false(cd$exact)
  expect_equal(cd$imposed_band, c(0.195, 0.205) + c(-1e-8, 1e-8))
  expect_true(all(cd$held_count < 0.195))                 # outside the literal interval
  expect_equal(unname(cd$held_count), unname(c(b$count$held_lower, b$count$held_upper)))
  # an observed statistic and a printed kappa are exact; a number is converted
  expect_true(bvd_bounds(winnipeg, "agreement", given = "kappa")$conditions[[1]]$exact)
  expect_true(bvd_bounds(winnipeg, "agreement", given = "kappa", at = bvd_printed("0.21"))$conditions[[1]]$exact)
  expect_false(bvd_bounds(winnipeg, "agreement", given = "kappa", at = c(0.205, 0.215))$conditions[[1]]$exact)
})
