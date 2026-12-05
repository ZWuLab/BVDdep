test_that("the built-in coefficients match their definitions on the Winnipeg table", {
  P <- winnipeg / sum(winnipeg); p <- rowSums(P); q <- colSums(P); s <- 1:4
  po <- sum(diag(P)); pe <- sum(p * q)
  expect_equal(bvd_value(winnipeg, "agreement"), po)
  expect_equal(bvd_value(winnipeg, "kappa"), (po - pe) / (1 - pe))
  for (w in c("linear", "quadratic")) {
    W <- if (w == "linear") 1 - abs(outer(s, s, "-")) / 3 else 1 - outer(s, s, "-")^2 / 9
    pow <- sum(W * P); pew <- sum(W * outer(p, q))
    expect_equal(bvd_value(winnipeg, bvd_kappa(w)), (pow - pew) / (1 - pew))
    expect_equal(bvd_value(winnipeg, paste0("kappa_", w)), (pow - pew) / (1 - pew))
  }
  # the correlation of two score vectors expanded to one pair per subject
  xs <- rep(row(winnipeg), winnipeg); ys <- rep(col(winnipeg), winnipeg)
  expect_equal(bvd_value(winnipeg, "rho"), cor(xs, ys))
})

test_that("the printed kappas of Landis and Koch are reproduced", {
  pub <- fixture("03-published-examples.rds")$landis_koch
  for (nm in names(pub)) {
    expect_identical(round(bvd_value(pub[[nm]]$table, "kappa"), 3), pub[[nm]]$kappa_printed)
  }
})

test_that("counts and proportions of the same table give the same value", {
  for (ms in c("agreement", "kappa", "kappa_linear", "kappa_quadratic", "rho")) {
    expect_equal(bvd_value(winnipeg, ms), bvd_value(winnipeg / sum(winnipeg), ms))
  }
})

test_that("quadratic kappa is the stated function of the index moments", {
  # kappa_q = 2 s_IJ / (s_I^2 + s_J^2 + (m_I - m_J)^2), in the category indices
  for (tab in list(winnipeg, new_orleans)) {
    P <- tab / sum(tab); s <- 1:4; p <- rowSums(P); q <- colSums(P)
    mi <- sum(s * p); mj <- sum(s * q)
    cov <- sum(outer(s - mi, s - mj) * P)
    idx <- 2 * cov / (sum((s - mi)^2 * p) + sum((s - mj)^2 * q) + (mi - mj)^2)
    expect_equal(bvd_value(tab, "kappa_quadratic"), idx)
  }
})

test_that("agreement uses positions and ignores the scores", {
  m <- bvd_margins(winnipeg, scores_x = c(0, 1, 2, 5), scores_y = c(1, 2, 3, 9))
  expect_equal(bvd_value(m, "kappa"), bvd_value(winnipeg, "kappa"))
  expect_equal(bvd_value(m, "kappa_quadratic"), bvd_value(winnipeg, "kappa_quadratic"))
  expect_false(isTRUE(all.equal(bvd_value(m, "rho"), bvd_value(winnipeg, "rho"))))
})

test_that("a user weight matrix and a custom kernel work", {
  W <- 1 - abs(outer(1:4, 1:4, "-")) / 3
  expect_equal(bvd_value(winnipeg, bvd_kappa(W)), bvd_value(winnipeg, "kappa_linear"))
  near <- bvd_custom(function(x, y) abs(x - y) <= 1, label = "within one")
  P <- winnipeg / sum(winnipeg)
  expect_equal(bvd_value(winnipeg, near), sum(P[abs(row(P) - col(P)) <= 1]))
  G <- outer(1:4, 1:4)
  expect_equal(bvd_value(winnipeg, bvd_custom(G, affine = c(1, -2))), 1 - 2 * sum(G * P))
  expect_equal(bvd_value(winnipeg, bvd_custom(G, affine = function(m) c(length(m$px), 1))),
               4 + sum(G * P))
})

test_that("undefined cases and bad input stop with a message", {
  expect_error(bvd_value(matrix(c(5, 0, 0, 0), 2), "kappa"), "expected agreement is exactly one")
  expect_error(bvd_value(matrix(c(5, 3, 0, 0), 2), "rho"), "not defined")
  expect_error(bvd_value(matrix(1:6, 2), "kappa"), "square table")
  expect_error(bvd_value(winnipeg, "tau"), "Unknown coefficient")
  expect_error(bvd_value(bvd_margins(c(0.5, 0.5), c(0.5, 0.5)), "kappa"), "must be a table")
  expect_error(bvd_kappa("cubic"), "must be")
  expect_error(bvd_custom(1), "function of two scores")
  expect_error(bvd_custom(function(x, y) x, affine = c(1, 0)), "beta not zero")
  expect_error(bvd_value(winnipeg, bvd_custom(matrix(1, 2, 2))), "4 by 4 matrix")
  expect_error(bvd_value(winnipeg, bvd_kappa(diag(3))), "weight matrix is 3 by 3")
  named <- winnipeg; dimnames(named) <- list(c("a", "b", "c", "d"), c("a", "c", "b", "d"))
  expect_error(bvd_value(named, "kappa"), "row and column names differ")
  dimnames(named) <- list(letters[1:4], letters[1:4])
  expect_equal(bvd_value(named, "kappa"), bvd_value(winnipeg, "kappa"))
})

test_that("the shipped dataset is the two tables of Landis and Koch", {
  expect_identical(unname(ms_diagnosis$winnipeg), winnipeg)
  expect_identical(unname(ms_diagnosis$new_orleans), new_orleans)
  expect_identical(rownames(ms_diagnosis$winnipeg), colnames(ms_diagnosis$winnipeg))
  expect_equal(bvd_value(ms_diagnosis$winnipeg, "kappa"), bvd_value(winnipeg, "kappa"))
  # the category names travel to the returned tables
  b <- bvd_bounds(ms_diagnosis$winnipeg, "kappa")
  expect_identical(rownames(b$count$table_upper), c("certain", "probable", "possible", "doubtful"))
})

test_that("coefficients are computed stably, and undefined ones are refused", {
  # a constant rating has no correlation, whatever the roundoff of its margin
  expect_error(bvd_value(bvd_margins(rbind(c(6, 5, 10), 0), type = "probability"), "rho"), "not defined")
  # perfect negative correlation at a huge origin and at a huge unit
  anti <- diag(2)[, 2:1]
  for (s in list(2^52 + 0:1, c(0, 1e160), c(0, 1e-160), 1e5 + c(0, 1))) {
    expect_equal(bvd_value(bvd_margins(anti, scores_x = s, scores_y = s), "rho"), -1)
  }
  s <- 1e7 + 1:4
  expect_equal(bvd_value(bvd_margins(winnipeg, scores_x = s, scores_y = s), "rho"), bvd_value(winnipeg, "rho"),
               tolerance = 1e-12)
  # kappa when the expected agreement is next to one
  expect_equal(bvd_value(diag(c(1 - 1e-13, 1e-13)), "kappa"), 1)
  W <- matrix(c(1, 1, 1, 1 + 2^-40), 2)
  expect_equal(bvd_value(diag(2), bvd_kappa(W)), -1)
  # kappa through its definition, for the three built-in weights and a real-valued matrix
  P <- winnipeg / 149; ind <- outer(rowSums(P), colSums(P))
  for (w in list("unweighted", "linear", "quadratic", 0.5^abs(outer(1:4, 1:4, "-")))) {
    Wm <- if (is.character(w)) switch(w, unweighted = diag(4), linear = 1 - abs(outer(1:4, 1:4, "-")) / 3,
                                      quadratic = 1 - outer(1:4, 1:4, "-")^2 / 9) else w
    expect_equal(bvd_value(winnipeg, bvd_kappa(w)), (sum(Wm * P) - sum(Wm * ind)) / (1 - sum(Wm * ind)),
                 tolerance = 1e-12)
  }
})

test_that("input that is not a two-way table of usable numbers is refused or rescaled", {
  expect_error(bvd_margins(as.table(array(1, c(2, 2, 2)))), "two-way")
  expect_equal(bvd_margins(rep(1e308, 2), rep(1e308, 2), type = "probability")$px, c(0.5, 0.5))
  expect_error(bvd_margins(matrix(2^52, 2, 2)), "too large")
})

test_that("fractional weights with a common denominator are exact on count tables", {
  # the partial-credit weights of Landis and Koch (1977, Table 8): 1, 1/2, 1/4, 0 by distance
  W <- matrix(c(1, 0.5, 0.25, 0)[abs(outer(1:4, 1:4, "-")) + 1], 4, 4)
  pc <- bvd_kappa(W)
  P <- winnipeg / 149; ind <- outer(rowSums(P), colSums(P))
  expect_equal(bvd_value(winnipeg, pc), (sum(W * P) - sum(W * ind)) / (1 - sum(W * ind)), tolerance = 1e-12)
  expect_equal(round(c(bvd_value(winnipeg, pc), bvd_value(new_orleans, pc)), 3), c(0.315, 0.407))   # their equation (5.1)
  b <- bvd_bounds(winnipeg, "agreement", given = pc, at = c(0.3145, 0.3155))
  expect_identical(b$conditions[[1]]$imposed_stat, c(195, 195))       # quarter units of disagreement
  expect_identical(c(b$count$stat_lower, b$count$stat_upper), c(52, 90))
  # the parity of the agreement count is fixed by the margins and the statistic
  at <- bvd_attainable(winnipeg, "agreement", given = pc, at = c(0.3145, 0.3155))
  expect_identical(at$values$stat[at$values$status == "attained"], as.numeric(seq(52, 90, by = 2)))
  expect_identical(at$values$stat[at$values$status == "not attained"], as.numeric(seq(53, 89, by = 2)))
  at <- bvd_attainable(new_orleans, "agreement", given = pc, at = c(0.4065, 0.4075))
  expect_identical(at$values$stat[at$values$status == "attained"], as.numeric(seq(31, 43, by = 2)))
  # weights whose disagreement weights have no exact common unit fall back to the
  # tolerance band (1 - pi/4 and 1 - pi/5 are not whole multiples of one unit)
  expect_null(BVDdep:::.kappa_weights(matrix(c(1, pi / 4, pi / 5, 1), 2), 2)$S)
})

test_that("Spearman's correlation is the correlation of the ranks with ties", {
  for (tab in list(winnipeg, new_orleans, matrix(c(3, 0, 1, 0, 0, 0, 2, 0, 4), 3))) {
    xs <- rep(row(tab), tab); ys <- rep(col(tab), tab)
    expect_equal(bvd_value(tab, "spearman"), cor(xs, ys, method = "spearman"), tolerance = 1e-12)
    expect_equal(bvd_value(tab, bvd_spearman()), bvd_value(tab / sum(tab), "spearman"), tolerance = 1e-12)
  }
  # the scores of the margins are not used
  m <- bvd_margins(winnipeg, scores_x = c(0, 1, 5, 9), scores_y = c(0, 1, 5, 9))
  expect_equal(bvd_value(m, "spearman"), bvd_value(winnipeg, "spearman"))
  expect_error(bvd_value(matrix(c(5, 3, 0, 0), 2), "spearman"), "not defined")
})

test_that("independent reference: Spearman's bounds and attainable values equal the enumeration", {
  for (cs in list(list(r = c(3, 2, 1), cc = c(1, 2, 3)), list(r = c(2, 2, 2), cc = c(3, 1, 2)),
                  list(r = c(2, 1), cc = c(1, 2)))) {
    k <- length(cs$r)
    Tm <- enum_tables_margins(cs$r, cs$cc)
    sp <- enum_spearman(Tm, k)
    m <- bvd_margins(cs$r, cs$cc)
    b <- bvd_bounds(m, "spearman")
    expect_identical(unname(b$count$status), c("optimal", "optimal"))
    expect_equal(c(b$count$lower, b$count$upper), range(sp), tolerance = 1e-12)
    at <- bvd_attainable(m, "spearman")
    got <- sort(at$values$value[at$values$status == "attained"])
    expect_equal(got, sort(unique(round(sp, 12))), tolerance = 1e-10)
    # the statistic is the sum of the products of the doubled midranks, a whole number
    R2 <- 2 * cumsum(cs$r) - cs$r + 1; C2 <- 2 * cumsum(cs$cc) - cs$cc + 1
    N <- b$count$table_upper
    expect_identical(b$count$stat_upper, sum(outer(R2, C2) * N))
  }
  # a category without subjects: doubled midranks (2, 3, 3, 4) are not strictly increasing
  m <- bvd_margins(c(1, 0, 0, 1), c(1, 0, 0, 1))
  b <- bvd_bounds(m, "spearman")
  expect_equal(c(b$count$lower, b$count$upper), c(-1, 1))
  expect_identical(dim(b$count$table_lower), c(4L, 4L))
  # the category names are kept
  expect_identical(rownames(bvd_bounds(ms_diagnosis$winnipeg, "spearman")$count$table_upper),
                   rownames(ms_diagnosis$winnipeg))
  # a printed Spearman's correlation is converted in double precision
  z <- bvd_bounds(winnipeg, "agreement", given = "spearman", at = bvd_printed("0.6"))
  expect_false(z$conditions[[1]]$exact)
  expect_identical(unname(z$count$status), c("optimal", "optimal"))
})

test_that("regression: weights near a fraction are used as given, not as the fraction", {
  # 0.5 + 1e-11 is not a half: kappa uses the weight as given and no common denominator is found
  W <- diag(3); W[1, 2] <- 0.5 + 1e-11
  M <- diag(3)[c(2, 1, 3), ]
  direct <- function(W, M) {
    P <- M / sum(M); e <- sum(W * outer(rowSums(P), colSums(P)))
    (sum(W * P) - e) / (1 - e)
  }
  expect_equal(bvd_value(M, bvd_kappa(W)), direct(W, M), tolerance = 1e-15)
  expect_false(isTRUE(all.equal(bvd_value(M, bvd_kappa(W)), direct(replace(W, W > 0.4 & W < 0.6, 0.5), M),
                                tolerance = 1e-13)))
  expect_null(BVDdep:::.kappa_weights(W, 3)$S)
  pc <- matrix(c(1, 0.5, 0.25, 0)[abs(outer(1:4, 1:4, "-")) + 1], 4, 4)
  expect_null(BVDdep:::.kappa_weights(pc + 1e-11 * (row(pc) != col(pc)), 4)$S)
  # 1/3 as stored is not a third, so it gets no whole-number statistic (the
  # test of bvd_printed() "regression: a weight of 1/3 as stored ..." shows the
  # wrong certificate that treating it as a third gave); quarters are exact
  W3 <- matrix(c(1, 1 / 3, 0, 1 / 3, 1, 1 / 3, 0, 1 / 3, 1), 3)
  expect_null(BVDdep:::.kappa_weights(W3, 3)$S)
  expect_identical(BVDdep:::.kappa_weights(pc, 4)$den, 4)
})

test_that("regression: an exact common unit of the disagreement weights, and nothing else, is used", {
  # Disagreement weights 2^-52 off the diagonal: the weights 1 - 2^-52 are
  # stored exactly, 1 - w = 2^-52 is computed exactly, and kappa does not
  # change when the disagreement weights are multiplied by 2^52, so this kappa
  # is Cohen's kappa. Version 0.2.0 rounded 2^-52 * den to zero.
  W <- matrix(1 - 2^-52, 2, 2); diag(W) <- 1
  kw <- BVDdep:::.kappa_weights(W, 2)
  expect_identical(kw$Dn, 1 - diag(2))
  expect_identical(kw$wb, 2^-52)
  # the same with a factor that is not a power of two: 1 - pi/4 off the diagonal
  expect_identical(BVDdep:::.kappa_weights(matrix(c(1, pi / 4, pi / 4, 1), 2), 2)$Dn, 1 - diag(2))
  # a weight one unit in the last place below 1/2: 1 - w = 1/2 + 2^-53 exactly,
  # whose whole multiples of 2^-53 exceed 2^20, so there is no statistic
  W2 <- matrix(c(1, 0.5 - 2^-53, 0.75, 1), 2, byrow = TRUE)
  expect_null(BVDdep:::.kappa_weights(W2, 2)$S)
  # 1 - w rounded in double precision: no statistic (1 - 0.1 is not exact)
  expect_null(BVDdep:::.kappa_weights(matrix(c(1, 0.1, 0.1, 1), 2), 2)$S)
  # the units and their statistic for the partial-credit weights: quarters
  pc <- matrix(c(1, 0.5, 0.25, 0)[abs(outer(1:4, 1:4, "-")) + 1], 4, 4)
  expect_identical(BVDdep:::.kappa_weights(pc, 4)$S, 4 * (1 - pc))
  expect_match(BVDdep:::.kappa_weights(pc, 4)$stat_label, "units of 1/4")
})

test_that("regression: the score statistic of a correlation is offered only when it is exact", {
  # Scores (0, 2^27 + 1): the only nonzero product is (2^27 + 1)^2 = 2^54 + 2^28 + 1,
  # an odd number above 2^53 that no double holds, so no whole-number statistic.
  # Version 0.2.0 displayed 18014398777917440 for the table diag(1, 1).
  s <- c(0, 2^27 + 1)
  b <- bvd_bounds(bvd_margins(diag(c(1, 1)), scores_x = s, scores_y = s), "rho")
  expect_false(b$has_stat)
  expect_null(b$observed_stat)
  expect_identical(unname(b$count$status), c("optimal", "optimal"))
  # Scores (0, 2^25 + 1): the sum of products of diag(1, 1) is (2^25 + 1)^2 =
  # 2^50 + 2^26 + 1, exact in double precision, and it is displayed exactly
  s <- c(0, 2^25 + 1)
  b <- bvd_bounds(bvd_margins(diag(c(1, 1)), scores_x = s, scores_y = s), "rho")
  expect_true(b$has_stat)
  expect_identical(b$observed_stat, 2^50 + 2^26 + 1)
  # a large origin: the offset and the reduced sum together are guarded, so the
  # raw sum (2^51 + 1)^2 + ... is not displayed; the reduced statistic is
  s <- c(2^51, 2^51 + 1)
  b <- bvd_bounds(bvd_margins(diag(c(1, 1)), scores_x = s, scores_y = s), "rho")
  expect_true(b$has_stat)
  expect_match(b$stat_label, "counted from its lowest value")
  expect_identical(b$observed_stat, 1)
})

# ---- weights stated as fractions (bvd_kappa(weights, denominator)), version 0.3.1 ----

# The parts of two bvd_bounds results that must agree when the two kappas are
# one coefficient: the ends, their statuses and tables, the statistics, and
# per condition `exact` and the limits imposed. Labels may differ.
same_bounds <- function(b1, b2) {
  for (part in c("count", "probability")) {
    for (f in c("status", "lower", "upper", "table_lower", "table_upper", "stat_lower", "stat_upper",
                "free_lower", "free_upper")) {
      expect_identical(b1[[part]][[f]], b2[[part]][[f]], info = paste(part, f))
    }
  }
  expect_identical(b1$observed, b2$observed)
  expect_identical(b1$observed_stat, b2$observed_stat)
  expect_identical(length(b1$conditions), length(b2$conditions))
  for (j in seq_along(b1$conditions)) {
    expect_identical(b1$conditions[[j]]$exact, b2$conditions[[j]]$exact)
    expect_identical(b1$conditions[[j]]$imposed_stat, b2$conditions[[j]]$imposed_stat)
  }
}

# The kappa weights by distance: the numerators num[|i - j| + 1].
by_distance <- function(num, k) matrix(num[abs(outer(seq_len(k), seq_len(k), "-")) + 1], k, k)

test_that("fractions over 4 give the same coefficient as the dyadic weight matrix", {
  # 1, 1/2, 1/4, 0 are exact in binary, so the matrix form is exact already
  # (.exact_scale()); the fraction form must give the same binding and results
  Wd <- by_distance(c(1, 1 / 2, 1 / 4, 0), 4); Nd <- by_distance(c(4, 2, 1, 0), 4)
  kw1 <- BVDdep:::.kappa_weights(Wd, 4); kw2 <- BVDdep:::.kappa_weights(Nd, 4, 4)
  for (f in c("D", "S", "wa", "wb", "d0", "d1", "Dn", "den", "alpha", "stat_label")) {
    expect_identical(kw1[[f]], kw2[[f]], info = f)
  }
  tab <- matrix(c(22, 5, 0, 0, 4, 10, 2, 1, 1, 3, 8, 2, 0, 1, 4, 7), 4)
  k1 <- bvd_kappa(Wd); k2 <- bvd_kappa(Nd, denominator = 4)
  expect_identical(bvd_value(tab, k1), bvd_value(tab, k2))
  b1 <- bvd_bounds(tab, "agreement", given = k1, at = bvd_printed("0.6"))
  b2 <- bvd_bounds(tab, "agreement", given = k2, at = bvd_printed("0.6"))
  same_bounds(b1, b2)
  expect_true(b2$conditions[[1]]$exact)
  same_bounds(bvd_bounds(tab, k1), bvd_bounds(tab, k2))
  same_bounds(bvd_bounds(tab, k1, given = "agreement"), bvd_bounds(tab, k2, given = "agreement"))
})

test_that("linear and quadratic weights stated as fractions are the named kappas", {
  tab <- matrix(c(9, 3, 1, 0, 2, 7, 3, 1, 0, 2, 6, 2, 0, 1, 2, 5), 4)
  k <- 4L
  lin <- bvd_kappa(by_distance((k - 1):0, k), denominator = k - 1)
  quad <- bvd_kappa(by_distance((k - 1)^2 - (0:(k - 1))^2, k), denominator = (k - 1)^2)
  for (pair in list(list(lin, bvd_kappa("linear"), "0.55"), list(quad, bvd_kappa("quadratic"), "0.7"))) {
    kf <- pair[[1L]]; kn <- pair[[2L]]; pv <- bvd_printed(pair[[3L]])
    w1 <- BVDdep:::.kappa_weights(kn$weights, k); w2 <- BVDdep:::.kappa_weights(kf$weights, k, kf$denominator)
    for (f in c("D", "S", "wa", "wb", "d0", "d1", "Dn", "den", "alpha")) expect_identical(w1[[f]], w2[[f]], info = f)
    expect_identical(bvd_value(tab, kf), bvd_value(tab, kn))
    # a held printed kappa on count tables, both margins known
    same_bounds(bvd_bounds(tab, "agreement", given = kn, at = pv), bvd_bounds(tab, "agreement", given = kf, at = pv))
    same_bounds(bvd_bounds(tab, kn), bvd_bounds(tab, kf))
    # one margin free: held, and as the coefficient to bound
    mf <- bvd_margins(rowSums(tab), free = "column")
    same_bounds(bvd_bounds(mf, "agreement", given = kn, at = pv), bvd_bounds(mf, "agreement", given = kf, at = pv))
    same_bounds(bvd_bounds(mf, kn), bvd_bounds(mf, kf))
    same_bounds(bvd_bounds(mf, kn, given = "agreement", at = bvd_printed("0.6")),
                bvd_bounds(mf, kf, given = "agreement", at = bvd_printed("0.6")))
    # the attainable values, a table with given values, the region
    a1 <- bvd_attainable(tab, "agreement", given = kn, at = pv)
    a2 <- bvd_attainable(tab, "agreement", given = kf, at = pv)
    expect_identical(a1$values, a2$values); expect_identical(a1$tables, a2$tables)
    expect_identical(a1$conditions[[1]]$exact, a2$conditions[[1]]$exact)
    a1 <- bvd_attainable(tab, kn, given = "agreement"); a2 <- bvd_attainable(tab, kf, given = "agreement")
    expect_identical(a1$values[, c("value", "status", "on_lattice")], a2$values[, c("value", "status", "on_lattice")])
    expect_identical(a1$values$stat, a2$values$stat)
    t1 <- bvd_table(bvd_margins(tab), list(kn, "agreement"), list(pv, bvd_printed("0.6")))
    t2 <- bvd_table(bvd_margins(tab), list(kf, "agreement"), list(pv, bvd_printed("0.6")))
    expect_identical(t1$status, t2$status); expect_identical(t1$table, t2$table)
    r1 <- bvd_region(tab, list(kn, "agreement")); r2 <- bvd_region(tab, list(kf, "agreement"))
    expect_identical(unname(as.matrix(r1$vertices)), unname(as.matrix(r2$vertices)))
    expect_identical(r1$shape, r2$shape)
  }
})

test_that("thirds stated as fractions are compared in whole numbers, checked by enumeration", {
  # weights 1, 1/3, 0 by distance on three categories: the disagreement
  # numerators are 0, 2, 3 over 3. As a matrix, 1/3 is stored only
  # approximately and the condition is not exact; as fractions it is.
  N3 <- by_distance(c(3, 1, 0), 3); Dn <- by_distance(c(0, 2, 3), 3)
  r <- c(3, 2, 2); cc <- c(2, 3, 2); n <- sum(r)
  Tm <- enum_tables_margins(r, cc)
  kp <- enum_kappa_parts(Tm, Dn)
  ag <- enum_agree(Tm, 3)
  for (txt in c("0.3", "0.45", "-0.2")) {
    pv <- bvd_printed(txt)
    inside <- enum_in_printed(kp, pv$num_lower, pv$num_upper, pv$den)
    bm <- bvd_bounds(bvd_margins(r, cc), "agreement", given = bvd_kappa(N3 / 3), at = pv, tables = "count")
    bf <- bvd_bounds(bvd_margins(r, cc), "agreement", given = bvd_kappa(N3, denominator = 3), at = pv,
                     tables = "count")
    expect_false(isTRUE(bm$conditions[[1]]$exact))
    expect_true(bf$conditions[[1]]$exact)
    if (any(inside)) {
      expect_identical(bf$count$status, c(lower = "optimal", upper = "optimal"))
      expect_identical(c(bf$count$stat_lower, bf$count$stat_upper), range(ag[inside]))
    } else {
      expect_identical(unname(bf$count$status), c("infeasible", "infeasible"))
    }
  }
  # the range of the kappa itself on the tables of counts, with agreement held
  for (a0 in c(3, 4)) {
    sel <- ag == a0
    h <- kp$h[sel]; g <- kp$g[sel]
    ref <- range(h / g)
    bf <- bvd_bounds(bvd_margins(r, cc), bvd_kappa(N3, denominator = 3), given = "agreement",
                     at = c(a0 / n, a0 / n), tables = "count")
    expect_equal(c(bf$count$lower, bf$count$upper), ref, tolerance = 1e-12)
  }
  # four categories, weights 1, 2/3, 0, 0 by distance, one margin free: the
  # count ends of the kappa are settled by the iteration in whole numbers with
  # the fractions and are unresolved with the matrix as stored
  N4 <- by_distance(c(3, 2, 0, 0), 4); Dn4 <- by_distance(c(0, 1, 3, 3), 4)
  r4 <- c(2, 1, 2, 1)
  Tf <- enum_tables_rows(r4)
  kf <- enum_kappa_parts(Tf, Dn4)
  ok <- kf$g > 0
  bm <- bvd_bounds(bvd_margins(r4, free = "column"), bvd_kappa(N4 / 3), tables = "count")
  bf <- bvd_bounds(bvd_margins(r4, free = "column"), bvd_kappa(N4, denominator = 3), tables = "count")
  expect_identical(unname(bm$count$status), c("unresolved", "unresolved"))
  expect_identical(unname(bf$count$status), c("optimal", "optimal"))
  expect_equal(c(bf$count$lower, bf$count$upper), range(kf$h[ok] / kf$g[ok]), tolerance = 1e-12)
  # and a held printed kappa with the free margin, against the enumeration
  pv <- bvd_printed("0.2")
  inside <- ok & enum_in_printed(kf, pv$num_lower, pv$num_upper, pv$den)
  bf <- bvd_bounds(bvd_margins(r4, free = "column"), "agreement", given = bvd_kappa(N4, denominator = 3),
                   at = pv, tables = "count")
  expect_true(bf$conditions[[1]]$exact)
  expect_identical(c(bf$count$lower, bf$count$upper) * sum(r4), range(enum_agree(Tf, 4)[inside]))
})

test_that("a common factor of the fractions cancels", {
  k6 <- bvd_kappa(by_distance(c(6, 3, 0), 3), denominator = 6)
  k2 <- bvd_kappa(by_distance(c(2, 1, 0), 3), denominator = 2)
  w6 <- BVDdep:::.kappa_weights(k6$weights, 3, 6); w2 <- BVDdep:::.kappa_weights(k2$weights, 3, 2)
  expect_identical(w6, w2)
  expect_identical(w6$den, 2); expect_identical(w6$Dn, by_distance(c(0, 1, 2), 3))
  expect_identical(w6$stat_label, "total disagreement weight, in units of 1/2")
  tab <- matrix(c(8, 2, 1, 3, 6, 2, 0, 2, 7), 3)
  same_bounds(bvd_bounds(tab, "agreement", given = k6, at = bvd_printed("0.5")),
              bvd_bounds(tab, "agreement", given = k2, at = bvd_printed("0.5")))
  # a denominator that cancels completely: whole-number weights
  expect_identical(BVDdep:::.kappa_weights(diag(3) * 5, 3, 5)$stat_label, "total disagreement weight")
  # the measure keeps the numerators and the denominator as given
  expect_identical(k6$weights, by_distance(c(6, 3, 0), 3)); expect_identical(k6$denominator, 6)
})

test_that("weights stated as fractions are checked at entry", {
  N3 <- by_distance(c(3, 1, 0), 3)
  expect_error(bvd_kappa("linear", denominator = 3), "leave it NULL")
  expect_error(bvd_kappa(N3, denominator = 0), "positive whole number")
  expect_error(bvd_kappa(N3, denominator = 2.5), "positive whole number")
  expect_error(bvd_kappa(N3, denominator = c(3, 3)), "positive whole number")
  expect_error(bvd_kappa(N3, denominator = NA), "positive whole number")
  expect_error(bvd_kappa(N3, denominator = "3"), "positive whole number")
  expect_error(bvd_kappa(N3 / 3, denominator = 3), "whole numbers")
  expect_error(bvd_kappa(N3[, 1:2], denominator = 3), "square numeric matrix")
  expect_error(bvd_kappa(c(3, 1, 0), denominator = 3), "square numeric matrix")
  # reduced whole numbers above 2^20
  big <- matrix(1, 2, 2); diag(big) <- 2^21 + 1
  expect_error(bvd_kappa(big, denominator = 2^21 + 1), "2\\^20")
  # the wrong number of categories
  expect_error(bvd_bounds(matrix(1:16, 4), bvd_kappa(N3, denominator = 3)), "3 by 3")
  # totals over the subjects beyond exact arithmetic: an error, not a band
  W <- matrix(1, 2, 2); diag(W) <- 2^20                  # disagreement numerators 2^20 - 1 over 2^20
  kb <- bvd_kappa(W, denominator = 2^20)
  expect_error(bvd_bounds(bvd_margins(c(2^33, 2^33), c(2^33, 2^33)), "agreement", given = kb, at = c(0, 1)),
               "2\\^53")
  expect_error(bvd_bounds(bvd_margins(c(2^16, 2^16), free = "column"), kb), "2\\^52")
  # the same sizes are fine for distributions and for small counts
  expect_silent(bvd_value(matrix(c(3, 1, 1, 3), 2), kb))
})

# ---- repairs after the review of 2026-11-22 ----

test_that("regression: kappa with disagreements of both signs, exact when the whole numbers fit", {
  # numerators 5 - D over 5 with D = (0, 8; -3, 0): at margins (5, 20) and (10, 15) the
  # chance total is 8 (5)(15) - 3 (20)(10) = 0, so kappa is not defined, also for the table
  # scaled by 1e7, whose margins are reduced by their common factor first
  W5 <- 5 - rbind(c(0, 8), c(-3, 0)); k5 <- bvd_kappa(W5, denominator = 5)
  base <- rbind(c(2, 3), c(8, 12))
  expect_error(bvd_value(base, k5), "not defined")
  expect_error(bvd_value(1e7 * base, k5), "not defined")
  expect_error(bvd_bounds(1e7 * base, "agreement", given = k5), "not defined")
  # beyond the size guard (no common factor, sums of 1.2e17): the chance disagreement
  # 1.6e9 / (5 n^2) = 5.1e-9 against 0.384 for its absolute terms stops. Its exact value is
  # (E - n S) / E = (1600000008 - 8 (250000001)) / 1600000008 = -1/4; the version before the
  # repair returned -0.24999999322373645.
  N <- rbind(c(2e7, 3e7 + 1), c(8e7, 12e7))
  expect_error(bvd_value(N, k5), "cannot be computed reliably")
  expect_error(bvd_value(N / sum(N), k5), "cannot be computed reliably")
  # the same weights at margins without cancellation: exact, against the fraction
  N2 <- rbind(c(3, 1), c(2, 4)); r <- rowSums(N2); cc <- colSums(N2); n <- sum(N2)
  D <- 5 - W5
  expect_identical(bvd_value(N2, k5), (sum(D * outer(r, cc)) - n * sum(D * N2)) / sum(D * outer(r, cc)))
  # whole-number weights above 1: an exact zero chance total
  expect_error(bvd_value(matrix(1, 2, 2), bvd_kappa(matrix(c(2, 0, 0, 2), 2))), "not defined")
})

test_that("regression: the exact singleton kappa of a large table of counts (review 2.4)", {
  # E = a^2 - 2 b^2 = -1 and S = a - 2 b, all exact; kappa = (E - n S) / E
  a <- 9369319; bb <- 6625109
  N <- rbind(c(0, a, 0), c(0, 0, bb), c(0, 0, 0))
  W <- 3 - rbind(c(0, 1, 0), c(0, 0, -2), c(0, 0, 0)); k3 <- bvd_kappa(W, denominator = 3)
  expect_identical(a * a - 2 * bb * bb, -1)
  expect_identical(bvd_value(N, k3), -62072759630771)
  # the programs use the chance term from the exact total: the observed value agrees (the
  # version before the repair gave -61347733787808.266, 1.17 percent off)
  b <- bvd_bounds(N, k3, tables = "probability")
  expect_equal(b$observed, -62072759630771, tolerance = 1e-12)
})

test_that("regression: a custom kernel outside the normal range stops, for values and bounds", {
  m <- bvd_margins(c(1/4, 1/4, 1/2), c(1/4, 1/4, 1/2))
  expect_error(bvd_value(diag(c(1/4, 1/4, 1/2)), bvd_custom(diag(c(2^-1074, 0, 0)), affine = c(0, 2^1023))),
               "normal range")
  expect_error(bvd_bounds(m, bvd_custom(diag(c(1e300, 0, 0)), affine = c(0, 1e10))), "normal range")
  # ordinary small and large kernels are accepted
  expect_equal(bvd_value(diag(c(1/4, 1/4, 1/2)), bvd_custom(diag(c(1e-12, 0, 0)))), 0.25e-12, tolerance = 1e-12)
  expect_no_error(bvd_bounds(m, bvd_custom(1e12 * diag(3))))
})

test_that("regression: a kappa whose chance term cancels is computed in whole numbers at a count table", {
  # Disagreement weights 8 and -3 off the diagonal (2026-12-04). With these margins the
  # chance total is E = 8 r1 c2 - 3 r2 c1 = -120 whatever n0 is, and the table x has
  # sum(Dn * x) = 0, so its kappa is exactly 1. The other tables with the margins have
  # kappa near -n / 24 per unit of the statistic.
  for (f in list(list(n0 = 1e14, den = NULL), list(n0 = 2^47 - 37, den = 5))) {
    den <- if (is.null(f$den)) 1 else f$den
    x <- rbind(c(f$n0, 3), c(8, 0)); n <- sum(x)
    w <- bvd_kappa(den - rbind(c(0, 8), c(-3, 0)), denominator = f$den)
    expect_identical(bvd_value(x, w), 1)
    z <- bvd_bounds(x, w, given = "agreement", tables = "count")
    expect_identical(unname(z$count$status), c("optimal", "optimal"))
    expect_identical(c(z$count$lower, z$count$upper), c(1, 1))
    # held at its observed value, and at the value 1: the table itself, and kappa shown as 1
    for (at in list(NULL, 1)) {
      z <- bvd_bounds(x, "agreement", given = w, at = at, tables = "count")
      expect_identical(unname(z$count$status), c("optimal", "optimal"))
      expect_equal(c(z$count$lower, z$count$upper), rep(f$n0 / n, 2), tolerance = 1e-14)
      expect_identical(unname(z$count$held_upper), 1)
    }
    tb <- bvd_table(x, list("agreement", w), list(f$n0 / n, 1), tables = "count")
    expect_identical(tb$status, "optimal")
    # the four attainable values, against (E - n S) / E with S = 0, -5, -10, -15
    a <- bvd_attainable(x, w)$values
    expect_equal(sort(a$value[a$status == "attained"]), sort((-120 - n * c(0, -5, -10, -15)) / -120),
                 tolerance = 1e-13)
  }
})

test_that("regression: one calculation of a kappa from the integer total of a count table", {
  # (a) weights 5 and -3: disagreement weights 4 on the diagonal and -4 off it (2026-12-04).
  # The table has sum(Dn * N) = 0, so kappa is exactly 1; the sum of the absolute terms
  # passes 2^53, and the positive and the negative terms are added separately.
  x <- rbind(c(1125900056519200, 1125899796696160), c(1125899969911520, 1125899710088480))
  w <- bvd_kappa(matrix(c(-3, 5, 5, -3), 2, byrow = TRUE))
  expect_identical(bvd_value(x, w), 1)
  z <- bvd_bounds(x, w, given = "agreement", tables = "count")
  expect_identical(unname(z$count$status), c("optimal", "optimal"))
  expect_identical(c(z$count$lower, z$count$upper), c(1, 1))
  # (b) a kappa near zero, -1 / (n - 1): every output equals bvd_value()
  n <- 1e14
  x <- rbind(c(n - 2, 1), c(1, 0)); k <- bvd_kappa(rbind(c(1, -1), c(2, 1)))
  ref <- bvd_value(x, k)
  expect_equal(ref, -1 / (n - 1), tolerance = 1e-15)
  b <- bvd_bounds(x, k, given = "agreement", tables = "count")
  h <- bvd_bounds(x, "agreement", given = k, tables = "count")
  a <- bvd_attainable(x, k)$values
  expect_identical(c(b$observed, b$count$lower, b$count$upper), rep(ref, 3))
  expect_identical(unname(c(h$count$held_lower, h$count$held_upper)), rep(ref, 2))
  expect_true(any(a$value == ref))
})
