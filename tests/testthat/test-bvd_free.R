# Tests of the programs with one margin free. The references are complete
# enumeration of the tables of counts with the known row counts, and the
# vertices of the polytope of distributions found by solving linear systems
# (helper-enumeration.R); neither uses a solver.

# Kappa weights as agreement weights W and whole-number disagreement weights Dn
W_unw3 <- diag(3)
W_lin3 <- 1 - abs(outer(1:3, 1:3, "-")) / 2
Dn_lin3 <- abs(outer(1:3, 1:3, "-"))
# an asymmetric weight matrix: disagreement weights 0, 1/4, ..., 1
Dn_asym <- matrix(c(0, 3, 4, 1, 0, 2, 4, 2, 0), 3, byrow = TRUE)
W_asym <- 1 - Dn_asym / 4
near3 <- 1 * (abs(outer(1:3, 1:3, "-")) <= 1)

test_that("margins with one margin free: construction, printing and refusals", {
  m <- bvd_margins(c(3, 2, 1), free = "column")
  expect_identical(m$free, "column")
  expect_identical(m$type, "count")
  expect_identical(m$count_x, c(3, 2, 1))
  expect_null(m$py); expect_null(m$count_y)
  expect_output(print(m), "the margin of the second variable \\(columns\\) is free")
  m2 <- bvd_margins(NULL, c(0.5, 0.3, 0.2), free = "row")
  expect_identical(m2$type, "probability"); expect_identical(m2$free, "row")
  expect_equal(m2$py, c(0.5, 0.3, 0.2))
  expect_identical(bvd_margins(c(a = 1, b = 2), free = "column")$names_y, c("a", "b"))
  expect_error(bvd_margins(winnipeg, free = "column"), "full table")
  expect_error(bvd_margins(c(1, 2), c(2, 1), free = "column"), "two margins")
  expect_error(bvd_margins(c(1, 2), free = "row"), "leave `x` NULL")
  expect_error(bvd_margins(c(0.5, 1.6), free = "column"), "Cannot tell")
  expect_error(bvd_margins(c(0.5, 1.5), free = "column", type = "count"), "whole numbers")
  # a margins object without the element `free` (version 0.1.0) has both margins fixed
  m0 <- bvd_margins(new_orleans); m0$free <- NULL
  b0 <- bvd_bounds(m0, "kappa"); b1 <- bvd_bounds(new_orleans, "kappa")
  expect_identical(c(b0$count$lower, b0$count$upper), c(b1$count$lower, b1$count$upper))
})

test_that("functions that need both margins stop, and so do the coefficients not offered", {
  m <- bvd_margins(c(3, 2, 1), free = "column")
  expect_error(bvd_region(m, c("kappa", "agreement")), "needs both margins")
  expect_error(bvd_table(m, "kappa", 0.2), "needs both margins")
  expect_error(bvd_frechet(m), "needs both margins")
  expect_error(bvd_superadditive("kappa", m), "needs both margins")
  expect_error(bvd_bounds(m, "rho"), "not offered with a free margin")
  expect_error(bvd_bounds(m, "spearman"), "midranks")
  expect_error(bvd_bounds(m, "agreement", given = "rho", at = 0.2), "not offered with a free margin")
  expect_error(bvd_bounds(m, bvd_custom(diag(3), affine = function(mm) c(0, 1))), "function of the margins")
  expect_error(bvd_attainable(m, "kappa"), "no single whole-number statistic")
  expect_error(bvd_attainable(m, bvd_custom(0.5 * diag(3))), "no whole-number statistic")
  expect_error(bvd_bounds(m, "agreement", given = "kappa"), "holds only margins")
  # kappa needs a positive chance term on every table: one category with subjects is not enough
  expect_error(bvd_bounds(bvd_margins(c(4, 0), free = "column"), "kappa"), "not defined on every table")
})

test_that("independent reference: agreement with a printed kappa held equals complete enumeration", {
  cases <- list(
    list(r = c(5, 4, 3), Dn = 1 - W_unw3, W = W_unw3, text = "0.20", L = 195, U = 205, D = 1000),
    list(r = c(5, 4, 3), Dn = Dn_lin3, W = bvd_kappa("linear"), text = "0.4", L = 35, U = 45, D = 100),
    list(r = c(6, 3, 3), Dn = 1 - W_unw3, W = W_unw3, text = "0.0", L = -5, U = 5, D = 100),
    list(r = c(4, 3), Dn = 1 - diag(2), W = diag(2), text = "-0.1", L = -15, U = -5, D = 100),
    list(r = c(2, 5, 1), Dn = Dn_asym, W = W_asym, text = "0.15", L = 145, U = 155, D = 1000))
  for (cs in cases) {
    k <- length(cs$r)
    Tm <- enum_tables_rows(cs$r)
    inside <- enum_in_printed(enum_kappa_parts(Tm, cs$Dn), cs$L, cs$U, cs$D)
    agree <- enum_agree(Tm, k)
    m <- bvd_margins(cs$r, free = "column")
    held <- if (is.matrix(cs$W)) bvd_kappa(cs$W) else cs$W
    b <- bvd_bounds(m, "agreement", given = held, at = bvd_printed(cs$text))
    expect_true(cs$text == b$conditions[[1]]$printed)
    expect_true(b$conditions[[1]]$exact)
    if (any(inside)) {
      expect_identical(unname(b$count$status), c("optimal", "optimal"))
      expect_identical(c(b$count$stat_lower, b$count$stat_upper), range(agree[inside]))
      # the count range lies inside the range for distributions
      expect_true(b$probability$lower <= b$count$lower + 1e-9 && b$count$upper <= b$probability$upper + 1e-9)
      # and the attainable values are those of the enumeration
      at <- bvd_attainable(m, "agreement", given = held, at = bvd_printed(cs$text))
      expect_identical(sort(at$values$stat[at$values$status == "attained"]), sort(unique(agree[inside])))
      expect_false(any(at$values$status == "unresolved"))
    } else {
      expect_identical(unname(b$count$status), c("infeasible", "infeasible"))
    }
  }
})

test_that("independent reference: a kappa as target with another kappa held, both orientations", {
  # target: the asymmetric weights; held: unweighted kappa, printed
  for (cs in list(list(r = c(4, 3, 2), text = "0.2", L = 15, U = 25, D = 100),
                  list(r = c(3, 2, 1), text = "-0.1", L = -15, U = -5, D = 100),
                  list(r = c(1, 4, 3), text = "0.30", L = 295, U = 305, D = 1000))) {
    Tm <- enum_tables_rows(cs$r)
    inside <- enum_in_printed(enum_kappa_parts(Tm, 1 - W_unw3), cs$L, cs$U, cs$D)
    tp <- enum_kappa_parts(Tm[inside, , drop = FALSE], Dn_asym)
    ref <- range(tp$h / tp$g)
    # rows known, columns free
    b <- bvd_bounds(bvd_margins(cs$r, free = "column"), bvd_kappa(W_asym), given = "kappa",
                    at = bvd_printed(cs$text), tables = "count")
    expect_identical(unname(b$count$status), c("optimal", "optimal"))
    expect_equal(c(b$count$lower, b$count$upper), ref, tolerance = 1e-12)
    # the same problem on the transposed table: columns known, rows free
    bt <- bvd_bounds(bvd_margins(NULL, cs$r, free = "row"), bvd_kappa(t(W_asym)), given = "kappa",
                     at = bvd_printed(cs$text), tables = "count")
    expect_equal(c(bt$count$lower, bt$count$upper), ref, tolerance = 1e-12)
    # witnesses: the known margin, the held kappa in the printed interval (in
    # whole numbers), and the value of the end
    for (end in c("lower", "upper")) {
      N <- b$count[[paste0("table_", end)]]
      expect_identical(as.numeric(rowSums(N)), cs$r)
      expect_true(enum_in_printed(enum_kappa_parts(matrix(as.vector(N), 1L), 1 - W_unw3), cs$L, cs$U, cs$D))
      kp <- enum_kappa_parts(matrix(as.vector(N), 1L), Dn_asym)
      expect_equal(kp$h / kp$g, b$count[[end]], tolerance = 1e-12)
      expect_identical(b$count[[paste0("free_", end)]], unname(colSums(N)))
      Nt <- bt$count[[paste0("table_", end)]]
      expect_identical(as.numeric(colSums(Nt)), cs$r)
      expect_identical(bt$count[[paste0("free_", end)]], unname(rowSums(Nt)))
    }
  }
})

test_that("independent reference: several held measures, counts and distributions", {
  # unweighted kappa in [-0.2, 0.25] and at least 4 of 6 subjects within one category
  r <- c(3, 2, 1); n <- 6; p <- r / n
  Tm <- enum_tables_rows(r)
  ku <- enum_kappa_parts(Tm, 1 - W_unw3)
  inside <- 5 * ku$h >= -ku$g & 4 * ku$h <= ku$g & drop(Tm %*% as.vector(near3)) >= 4
  tp <- enum_kappa_parts(Tm[inside, , drop = FALSE], Dn_asym)
  near <- bvd_custom(near3, label = "within one category")
  for (free in c("column", "row")) {
    m <- if (free == "column") bvd_margins(r, free = "column") else bvd_margins(NULL, r, free = "row")
    W <- if (free == "column") W_asym else t(W_asym)
    nr <- if (free == "column") near else bvd_custom(t(near3))
    b <- bvd_bounds(m, bvd_kappa(W), given = list("kappa", nr), at = list(c(-0.2, 0.25), c(4 / 6, Inf)))
    expect_identical(unname(c(b$count$status, b$probability$status)), rep("optimal", 4))
    expect_equal(c(b$count$lower, b$count$upper), range(tp$h / tp$g), tolerance = 1e-12)
    # numbers as limits: the conditions are not exact, and the band is recorded
    expect_false(b$conditions[[1]]$exact)
    expect_equal(b$conditions[[1]]$imposed_band, c(-0.2, 0.25) + c(-1e-8, 1e-8))
    # distributions: the ends equal the extremes over the vertices of the polytope
    kin <- kappa_ineq(W_unw3, p, -0.2, 0.25)
    V <- enum_vertices(p, rbind(kin$A, as.vector(near3)), c(kin$b, 4 / 6))
    vk <- apply(V, 1L, dist_kappa, W = W_asym)
    expect_equal(c(b$probability$lower, b$probability$upper), range(vk), tolerance = 1e-8)
    # the count ends differ from the distribution ends here
    expect_true(b$probability$lower < b$count$lower - 0.01 && b$count$upper < b$probability$upper - 0.01)
  }
})

test_that("independent reference: linear targets for distributions equal the vertex enumeration", {
  # agreement with linear-weights kappa in [0.3, 0.5], row margin (5, 4, 3) / 12
  p <- c(5, 4, 3) / 12
  kin <- kappa_ineq(W_lin3, p, 0.3, 0.5)
  V <- enum_vertices(p, kin$A, kin$b)
  agree <- V[, c(1, 5, 9)] %*% rep(1, 3)
  b <- bvd_bounds(bvd_margins(p, free = "column"), "agreement", given = "kappa_linear", at = c(0.3, 0.5))
  expect_identical(unname(b$probability$status), c("optimal", "optimal"))
  expect_equal(c(b$probability$lower, b$probability$upper), range(agree), tolerance = 1e-8)
  # kappa itself on two categories with nothing held
  p2 <- c(0.7, 0.3)
  V2 <- enum_vertices(p2)
  b2 <- bvd_bounds(bvd_margins(p2, free = "column"), "kappa")
  expect_equal(c(b2$probability$lower, b2$probability$upper),
               range(apply(V2, 1L, dist_kappa, W = diag(2))), tolerance = 1e-8)
  # an infinite limit: kappa at least 0.1, agreement as the target
  kin <- kappa_ineq(W_unw3, p, 0.1, Inf)
  V <- enum_vertices(p, kin$A, kin$b)
  b3 <- bvd_bounds(bvd_margins(p, free = "column"), "agreement", given = "kappa", at = c(0.1, Inf))
  expect_equal(c(b3$probability$lower, b3$probability$upper), range(V[, c(1, 5, 9)] %*% rep(1, 3)),
               tolerance = 1e-8)
})

test_that("infeasible: a printed kappa that no count table has", {
  # two subjects in two categories: the kappas of the four tables are 1, -1, 0 and 0
  m <- bvd_margins(c(1, 1), free = "column")
  b <- bvd_bounds(m, "agreement", given = "kappa", at = bvd_printed("0.5"))
  expect_identical(unname(b$count$status), c("infeasible", "infeasible"))
  expect_identical(unname(b$probability$status), c("optimal", "optimal"))
  at <- bvd_attainable(m, "agreement", given = "kappa", at = bvd_printed("0.5"))
  expect_identical(unname(at$status), c("infeasible", "infeasible"))
  bk <- bvd_bounds(m, "kappa", given = "agreement", at = bvd_printed("0.25"))
  expect_identical(unname(bk$count$status), c("infeasible", "infeasible"))
  expect_match(paste(bk$notes, collapse = " "), "printed value")
  # no distribution either: agreement above one
  z <- bvd_bounds(m, "kappa", given = "agreement", at = c(1.1, 2))
  expect_identical(unname(z$probability$status), c("infeasible", "infeasible"))
})

test_that("a largest kappa that is negative, and a single feasible table", {
  # row counts (2, 1) with no agreement: the only table has rows (0, 2) and (1, 0), kappa -4/5
  b <- bvd_bounds(bvd_margins(c(2, 1), free = "column"), "kappa", given = "agreement", at = 0)
  expect_identical(unname(c(b$count$status, b$probability$status)), rep("optimal", 4))
  expect_equal(c(b$count$lower, b$count$upper), c(-0.8, -0.8), tolerance = 1e-12)
  expect_equal(c(b$probability$lower, b$probability$upper), c(-0.8, -0.8), tolerance = 1e-8)
  expect_identical(unname(b$count$table_upper), rbind(c(0, 2), c(1, 0)))
})

test_that("independent reference: the kappa range of the counts equals the enumeration, no condition", {
  for (r in list(c(5, 4, 3), c(2, 1), c(1, 1, 1))) {
    k <- length(r)
    Tm <- enum_tables_rows(r)
    for (wt in list(list(W = diag(k), Dn = 1 - diag(k)),
                    if (k == 3) list(W = W_asym, Dn = Dn_asym))) {
      if (is.null(wt)) next
      kp <- enum_kappa_parts(Tm, wt$Dn)
      b <- bvd_bounds(bvd_margins(r, free = "column"), bvd_kappa(wt$W), tables = "count")
      expect_equal(c(b$count$lower, b$count$upper), range(kp$h / kp$g), tolerance = 1e-12)
    }
  }
})

test_that("consistency: the second margin held by k - 1 column indicators gives the fixed-margin answer", {
  r <- c(5, 4, 3); cc <- c(3, 6, 3); n <- 12; k <- 3
  ind <- lapply(1:(k - 1), function(j) {
    G <- matrix(0, k, k); G[, j] <- 1
    bvd_custom(G, label = sprintf("share of column %d", j))
  })
  shares <- as.list(cc[1:(k - 1)] / n)
  fixed <- bvd_margins(r, cc)
  free <- bvd_margins(r, free = "column")
  # kappa as the target
  a <- bvd_bounds(fixed, "kappa_linear")
  z <- bvd_bounds(free, "kappa_linear", given = ind, at = shares)
  expect_equal(c(z$count$lower, z$count$upper), c(a$count$lower, a$count$upper), tolerance = 1e-12)
  expect_equal(c(z$probability$lower, z$probability$upper), c(a$probability$lower, a$probability$upper),
               tolerance = 1e-8)
  # agreement as the target, with a kappa held
  a <- bvd_bounds(fixed, "agreement", given = "kappa", at = c(0.1, 0.3))
  z <- bvd_bounds(free, "agreement", given = c(list("kappa"), ind), at = c(list(c(0.1, 0.3)), shares))
  expect_identical(c(z$count$stat_lower, z$count$stat_upper), c(a$count$stat_lower, a$count$stat_upper))
  expect_equal(c(z$probability$lower, z$probability$upper), c(a$probability$lower, a$probability$upper),
               tolerance = 1e-8)
})

test_that("the attainable values of agreement with the free margin equal the enumeration", {
  r <- c(4, 3, 2); k <- 3
  Tm <- enum_tables_rows(r)
  agree <- enum_agree(Tm, k)
  kp <- enum_kappa_parts(Tm, Dn_lin3)
  inside <- enum_in_printed(kp, 25, 35, 100)          # linear-weights kappa printed "0.3"
  m <- bvd_margins(r, free = "column")
  at <- bvd_attainable(m, "agreement", given = "kappa_linear", at = bvd_printed("0.3"))
  expect_identical(sort(at$values$stat[at$values$status == "attained"]), sort(unique(agree[inside])))
  expect_true(all(at$values$on_lattice))             # agreement moves in steps of one
  for (j in which(at$values$status == "attained")) {
    N <- at$tables[[j]]
    expect_identical(as.numeric(rowSums(N)), r)
    expect_identical(sum(diag(N)), at$values$stat[j])
  }
  expect_output(print(at), "the column totals are free")
  # a whole-number kernel whose differences within a row are even: the lattice has step 2
  g2 <- bvd_custom(2 * diag(3), label = "twice the agreement")
  at2 <- bvd_attainable(m, g2)
  expect_identical(at2$lattice_step, 2)
  expect_false(any(at2$values$status[!at2$values$on_lattice] == "attained"))
  expect_identical(sort(at2$values$stat[at2$values$status == "attained"]), sort(unique(2 * agree)))
})

test_that("weights without a common denominator: the count range of a kappa is unresolved", {
  # 1 - pi/4 and 1 - pi/5 are not whole multiples of one unit
  W <- matrix(c(1, pi / 4, pi / 5, 1), 2)
  b <- bvd_bounds(bvd_margins(c(3, 2), free = "column"), bvd_kappa(W))
  expect_identical(unname(b$count$status), c("unresolved", "unresolved"))
  expect_match(paste(b$notes, collapse = " "), "not whole multiples .* of one common unit")
  expect_identical(unname(b$probability$status), c("optimal", "optimal"))
  V <- enum_vertices(c(3, 2) / 5)
  expect_equal(c(b$probability$lower, b$probability$upper), range(apply(V, 1L, dist_kappa, W = W)),
               tolerance = 1e-8)
})

test_that("printing names the free margin and the free totals", {
  m <- bvd_margins(c(5, 4, 3), free = "column")
  b <- bvd_bounds(m, "agreement", given = "kappa", at = bvd_printed("0.20"))
  out <- paste(capture.output(print(b)), collapse = " ")
  expect_match(out, "Held fixed: the row totals")
  expect_match(out, "the column totals are free")
  expect_match(out, "column totals of the two tables")
  expect_false(grepl(",  ", out, fixed = TRUE))          # numbers without padding
  expect_null(b$frechet)
  expect_null(b$observed)
  expect_equal(unname(b$conditions[[1]]$held_count), unname(c(b$count$held_lower, b$count$held_upper)))
})

test_that("regression: disagreement weights with a common factor give Cohen's kappa, with a free margin", {
  # Off-diagonal weights 1 - 2^-52: the disagreement weights are 2^-52 times
  # those of Cohen's kappa, which this kappa therefore is. With two subjects,
  # one in each row category, the four tables have kappas -1, 0, 0, 1 by
  # enumeration in whole numbers. Version 0.2.0 refused the coefficient.
  W <- matrix(1 - 2^-52, 2, 2); diag(W) <- 1
  kp <- enum_kappa_parts(enum_tables_rows(c(1, 1)), 1 - diag(2))
  ok <- kp$g > 0
  b <- bvd_bounds(bvd_margins(c(1, 1), free = "column"), bvd_kappa(W), tables = "count")
  expect_identical(unname(b$count$status), c("optimal", "optimal"))
  expect_identical(c(b$count$lower, b$count$upper), range(kp$h[ok] / kp$g[ok]))
  expect_identical(c(b$count$lower, b$count$upper), c(-1, 1))
})

test_that("regression: a nonnegative combination held at zero forces its cells to zero, free margin", {
  # Held: 0 * P11 + e * P12 + 1 * P21 + 0 * P22 = 0 with e = 1 - (1 - 1e-13) > 0.
  # Every cell is nonnegative, so P12 = P21 = 0, and with the row margin
  # (1/2, 1/2) the only table is diag(1/2, 1/2): exact agreement is exactly 1.
  # Version 0.2.0 set e to zero and returned [0.5, 1] as optimal.
  e <- 1 - (1 - 1e-13)
  expect_true(e > 0)
  G <- matrix(c(0, 1, e, 0), 2)                     # column-major: G[1, 2] = e, G[2, 1] = 1
  m <- bvd_margins(c(0.5, 0.5), free = "column")
  b <- bvd_bounds(m, "agreement", given = bvd_custom(G), at = 0)
  expect_identical(unname(b$probability$status), c("optimal", "optimal"))
  expect_identical(c(b$probability$lower, b$probability$upper), c(1, 1))
  # the same for tables of counts with row counts (3, 2): only diag(3, 2)
  mc <- bvd_margins(c(3, 2), free = "column")
  bc <- bvd_bounds(mc, "agreement", given = bvd_custom(G), at = 0)
  expect_identical(unname(bc$probability$status), c("optimal", "optimal"))
  expect_equal(c(bc$probability$lower, bc$probability$upper), c(1, 1), tolerance = 0)
  # a held value just above zero is not such a face: the small coefficient is
  # kept, and since the solver cannot represent it the answer is unresolved
  b2 <- bvd_bounds(m, "agreement", given = bvd_custom(G), at = c(0, 1e-20))
  expect_identical(unname(b2$probability$status), c("unresolved", "unresolved"))
})

test_that("regression: the whole-number iteration for kappa never forms an inexact product", {
  # Row counts (2, 1, 2) and disagreement weights 1e9 + M. Complete enumeration
  # of the 108 tables gives the largest kappa h / g = 42 / 25000000202, that
  # is 21 / 12500000101 in lowest terms. Here
  # every g is below 2^35 and every |h| below 2^7, so the cross products
  # h1 * g2 that compare two kappas are exact in double precision. Version
  # 0.2.0 formed products above 2^53 and returned 42 / 25000000242 as optimal.
  D <- 1e9 + matrix(c(14, 7, 6, 6, 8, 7, 11, 7, 9), 3, byrow = TRUE)
  r <- c(2, 1, 2)
  Tm <- enum_tables_rows(r)
  expect_identical(nrow(Tm), 108L)
  kp <- enum_kappa_parts(Tm, D)
  expect_true(all(kp$g > 0 & kp$g < 2^35 & abs(kp$h) < 2^7))
  best <- 1L
  for (i in seq_along(kp$h)) if (kp$h[i] * kp$g[best] > kp$h[best] * kp$g[i]) best <- i
  gd <- BVDdep:::.gcd(abs(c(kp$h[best], kp$g[best])))
  expect_identical(c(kp$h[best], kp$g[best]) / gd, c(21, 12500000101))
  b <- bvd_bounds(bvd_margins(r, free = "column"), bvd_kappa(1 - D), tables = "count")
  for (e in c("lower", "upper")) {
    st <- b$count$status[[e]]
    expect_true(st %in% c("optimal", "unresolved"))
    if (e == "upper" && st == "optimal") {
      N <- b$count$table_upper
      kn <- enum_kappa_parts(matrix(as.vector(N), 1L), D)
      expect_identical(kn$h * kp$g[best], kp$h[best] * kn$g)
    }
  }
  expect_identical(unname(b$count$status), c("unresolved", "unresolved"))
  expect_match(paste(b$notes, collapse = " "), "too large for exact arithmetic")
})

test_that("regression: counts too large for exact arithmetic are named as such, not as weights", {
  # Cohen's kappa has whole-number weights; with 1e8 subjects the totals of
  # the iteration exceed what double precision holds exactly.
  b <- bvd_bounds(bvd_margins(c(5e7, 5e7), free = "column"), "kappa", tables = "count")
  expect_identical(unname(b$count$status), c("unresolved", "unresolved"))
  expect_match(paste(b$notes, collapse = " "), "too large for exact arithmetic")
  expect_false(grepl("common unit", paste(b$notes, collapse = " ")))
})

# ---- repairs after the review of 2026-11-22 ----

test_that("regression: a free-margin held coefficient below the old zeroing threshold is kept", {
  # Rows (1/2, 1/4, 1/4) known, columns free; kernel rows (1, 1/64, 0), 2^41 and 2^42
  # everywhere, held at 3 * 2^39 + 65/512. Removing the row effects is exact and leaves
  # P11 + P12 / 64 = 65/512 with P12 in [0, 1/2 - P11], so P11 runs over [61/504, 65/512].
  # The version before the repair set 1/64 to zero (below 64 eps 2^42 = 1/16) and returned
  # [65/512, 65/512] as optimal.
  G <- rbind(c(1, 1/64, 0), rep(2^41, 3), rep(2^42, 3)); H <- matrix(0, 3, 3); H[1, 1] <- 1
  b <- bvd_bounds(bvd_margins(c(1/2, 1/4, 1/4), free = "column"), bvd_custom(H), bvd_custom(G),
                  at = 3 * 2^39 + 65/512)
  expect_identical(unname(b$probability$status), c("optimal", "optimal"))
  expect_equal(c(b$probability$lower, b$probability$upper), c(61 / 504, 65 / 512), tolerance = 1e-12)
})

test_that("regression: ordinary free-margin problems keep the results of the version before the repairs", {
  # a held kappa and a held linear coefficient with the column margin free: the ends for
  # distributions and for tables of counts of BVDdep 0.3.1 before the repairs of
  # 2026-11-22, run on that day
  m <- bvd_margins(c(44, 47, 35, 23), free = "column")
  near <- bvd_custom(function(x, y) abs(x - y) <= 1, label = "within one")
  ends <- function(b) c(b$probability$lower, b$probability$upper, b$count$lower, b$count$upper)
  expect_equal(ends(bvd_bounds(m, "agreement", "kappa", at = bvd_printed("0.208"))),
               c(0.34179520698844934, 0.45592886090923301, 0.34228187919463088, 0.44966442953020136),
               tolerance = 1e-10)
  expect_equal(ends(bvd_bounds(m, "kappa", near, at = c(0.7, 0.8))),
               c(-0.44543406643488659, 0.73907575864419428, -0.44537760416666666, 0.73739866055692638),
               tolerance = 1e-10)
  expect_equal(ends(bvd_bounds(m, "kappa_quadratic", "kappa", at = c(0.15, 0.25))),
               c(-0.86118752131275689, 0.82226786378987671, -0.8605047329692137, 0.82183802945686268),
               tolerance = 1e-10)
})

test_that("regression: one margin free, a small entry of a held kernel that rounding hides is not dropped", {
  # The construction of the fixed-margin test of test-bvd_solver.R with one margin free
  # (2026-12-04): the entry 1 + 2^-52 beside 2^50 decides the answer, P12 = 0.
  p <- c(1/2, 1/4, 1/4)
  K <- E <- matrix(0, 3, 3); K[2, 3] <- 1; E[1, 2] <- 1
  run <- function(M, L, free) {
    G <- rbind(c(-1, 1 + 2^-52, -1), c(M, M, M + L), c(0, 0, 0))
    o <- function(z) if (free == "row") t(z) else z
    m <- if (free == "row") bvd_margins(NULL, p, free = free) else bvd_margins(p, free = free)
    bvd_bounds(m, bvd_custom(o(E)), list(bvd_custom(o(G)), bvd_custom(o(K))), list(-1/2 + M/4 + L/8, 1/8))$probability
  }
  for (free in c("column", "row")) {
    s <- run(2^50, 2^32, free)
    expect_identical(unname(s$status), c("unresolved", "unresolved"))
    s <- run(2^20, 2^10, free)
    expect_identical(unname(s$status), c("optimal", "optimal"))
    expect_equal(c(s$lower, s$upper), c(0, 0), tolerance = 1e-7)
  }
})

test_that("regression: one margin free, the rows of the kappa program lose their row effects", {
  # Held: the measure d P22 written with a large part M in every cell and alpha = -M
  # (2026-12-04). With it at zero, P22 = 0 and kappa = 2 P11 - 1 runs from -1 to 0.
  for (power in c(20, 54, 60)) {
    M <- 2^power; d <- if (power <= 50) 1 else M * 2^-52
    hold <- bvd_custom(rbind(c(M, M), c(M, M + d)), affine = c(-M, 1))
    s <- bvd_bounds(bvd_margins(c(1/2, 1/2), free = "column", type = "probability"), "kappa",
                    given = hold, at = 0)$probability
    expect_identical(unname(s$status), c("optimal", "optimal"))
    expect_equal(c(s$lower, s$upper), c(-1, 0), tolerance = 1e-7)
  }
  # a limit that the conversion rounds by 1/3 of a kernel unit: not solved
  G <- matrix(6004799503160661, 2, 2); G[2, 2] <- 6004799503160662
  s <- bvd_bounds(bvd_margins(c(1/2, 1/2), free = "column", type = "probability"), "kappa",
                  given = bvd_custom(G, affine = c(-2^54, 3)), at = 0)$probability
  expect_identical(unname(s$status), c("unresolved", "unresolved"))
})

test_that("regression: one margin free, count bands and tiny kernels at the limits of double precision", {
  # the band limits of the held measure round to 2^54, and the table diag(6, 2) has it
  M <- 2^54
  s <- bvd_bounds(bvd_margins(c(6, 2), type = "count", free = "column"), bvd_custom(matrix(c(0, 0, 0, 1), 2)),
                  given = list(bvd_custom(rbind(c(M, M), c(M, M + 4)), affine = c(-M, 1)), "agreement"),
                  at = list(1, 1), tables = "count")
  expect_identical(unname(s$count$status), c("unresolved", "unresolved"))
  # a kernel and a slope whose products with the probabilities underflow
  G <- matrix(-2^-550, 2, 2); G[1, 2] <- 2^-495
  expect_error(bvd_bounds(bvd_margins(c(1/2, 1/2), free = "column", type = "probability"),
                          bvd_custom(matrix(c(0, 0, 1, 0), 2), affine = c(0, 2^55)),
                          given = bvd_custom(G, affine = c(0, 2^-525)), at = 0),
               "leave the normal range")
})
