# ==============================================================================
# File: test-bvd_tau.R
# Purpose: Tests of Kendall's tau (bvd_tau.R): its value against counts of
#   concordant and discordant pairs and against stats::cor(), the tie
#   factors, the three ways bvd_bounds() computes its range (the Frechet
#   tables, the linear and integer programs with a binary variable, the
#   branch and bound), exact ends, a badly scaled held row, interruptions, an
#   empty set of distributions, and every use that is not offered. Every
#   expected value is computed here by exact or independent means: a double sum
#   over pairs of cells, complete enumeration of tables of counts, the vertices
#   of small polytopes by solving linear systems, or fractions derived in
#   rational arithmetic.

#################### INDEPENDENT REFERENCES ####################

# T(P) by the double sum over ordered pairs of cells, with the matrix of signs.
ref_T <- function(P) {
  P <- as.matrix(P)
  ii <- as.vector(row(P)); jj <- as.vector(col(P))
  S <- outer(ii, ii, function(a, b) sign(a - b)) * outer(jj, jj, function(a, b) sign(a - b))
  v <- as.vector(P)
  sum(v * (S %*% v))
}

# Concordant and discordant pairs of distinct subjects of a table of counts,
# counted subject by subject.
ref_pairs <- function(N) {
  x <- rep(row(N), N); y <- rep(col(N), N)
  s <- outer(x, x, function(a, b) sign(a - b)) * outer(y, y, function(a, b) sign(a - b))
  up <- upper.tri(s)
  c(C = sum(s[up] > 0), D = sum(s[up] < 0), n = length(x))
}

# The vertices of {P >= 0 with row sums p and column sums q, A vec(P) >= b}
# (cells column-major): every choice of r * c - (r + c - 1) active
# inequalities gives a linear system, solved when it has full rank.
ref_vertices <- function(p, q, A = NULL, b = NULL) {
  r <- length(p); k <- length(q); nc <- r * k
  ii <- rep(seq_len(r), times = k); jj <- rep(seq_len(k), each = r)
  Eq <- rbind(t(sapply(seq_len(r), function(i) as.numeric(ii == i))),
              t(sapply(seq_len(k), function(j) as.numeric(jj == j))))
  Ineq <- rbind(diag(nc), A); rhs <- c(rep(0, nc), b)
  sets <- utils::combn(nrow(Ineq), nc - (r + k - 1L))
  out <- list()
  for (s in seq_len(ncol(sets))) {
    M <- rbind(Eq, Ineq[sets[, s], , drop = FALSE])
    if (qr(M)$rank < nc) next
    z <- qr.solve(M, c(p, q, rhs[sets[, s]]))
    if (max(abs(Eq %*% z - c(p, q))) < 1e-10 && all(Ineq %*% z >= rhs - 1e-10)) out[[length(out) + 1L]] <- z
  }
  do.call(rbind, out)
}

# T of each enumerated table of counts (one table per row, cells column-major).
ref_T_rows <- function(Tm, r, n) apply(Tm, 1L, function(v) ref_T(matrix(v, r) / n))

# Enclosure of an exact end by the two computed bounds of an end, to the
# tolerance tol = 1e-8 of the call: the solver meets each constraint to about
# 1e-9, and a table that misses a held limit by that much can move T by a few
# times as much.
encloses <- function(exact, inner, outer, end, slack = 1e-8) {
  if (end == "lower") outer - slack <= exact && exact <= inner + slack else
    inner - slack <= exact && exact <= outer + slack
}

u3 <- rep(1 / 3, 3)

#################### THE COEFFICIENT ####################

test_that("independent reference: T and tau-a against counts of pairs, tau-b against stats::cor", {
  set.seed(20261122)
  for (rep in 1:40) {
    r <- sample(2:5, 1L); k <- sample(2:5, 1L)
    N <- matrix(stats::rpois(r * k, 2), r, k); N[1, 1] <- N[1, 1] + 1   # at least one subject
    pr <- ref_pairs(N); n <- pr[["n"]]
    tau_a <- bvd_value(N, bvd_tau())
    # two subjects drawn with replacement: T(N/n) = 2 (C - D) / n^2
    expect_equal(tau_a, 2 * (pr[["C"]] - pr[["D"]]) / n^2, tolerance = 1e-12)
    expect_equal(tau_a, ref_T(N / n), tolerance = 1e-12)
    # the sample tau-a over the pairs of distinct subjects is n / (n - 1) times it
    expect_equal(n / (n - 1) * tau_a, (pr[["C"]] - pr[["D"]]) / (n * (n - 1) / 2), tolerance = 1e-12)
    x <- rep(row(N), N); y <- rep(col(N), N)
    if (length(unique(x)) > 1L && length(unique(y)) > 1L) {
      expect_equal(bvd_value(N, "tau_b"), stats::cor(x, y, method = "kendall"), tolerance = 1e-12)
    } else {
      expect_error(bvd_value(N, "tau_b"), "tau-b is not defined")
    }
  }
})

test_that("independent reference: the tie factors keep their digits for a rare category", {
  e <- 1e-12
  P <- matrix(c(1 - e, 0, 0, e), 2)
  # T = 2 e (1 - e) and d_X = d_Y = 2 e (1 - e), so tau-b is exactly one; the form
  # 1 - sum p^2 would lose about four digits here
  expect_equal(bvd_value(P, bvd_tau("b")), 1, tolerance = 1e-12)
  expect_equal(bvd_value(P, bvd_tau()), 2 * e * (1 - e), tolerance = 1e-12)
})

test_that("consistency: the measure objects, the short names and the print", {
  expect_identical(bvd_tau(), BVDdep:::.as_measure("tau_a"))
  expect_identical(bvd_tau("b"), BVDdep:::.as_measure("tau_b"))
  expect_output(print(bvd_tau("b")), "Kendall's tau-b")
  expect_error(bvd_tau("c"), "should be one of")
})

#################### NOTHING HELD: THE FRECHET TABLES ####################

test_that("independent reference: with nothing held the ends are T at the Frechet tables and bound every table of counts", {
  for (mg in list(list(c(3, 2, 2), c(2, 3, 2)), list(c(2, 2, 1, 2), c(3, 1, 3)), list(c(4, 3), c(1, 3, 3)))) {
    a <- mg[[1]]; cc <- mg[[2]]; n <- sum(a); r <- length(a)
    m <- bvd_margins(a, cc)
    fr <- bvd_frechet(m)
    Tm <- enum_tables_margins(a, cc)
    Tv <- ref_T_rows(Tm, r, n)
    for (ty in c("a", "b")) {
      den <- if (ty == "a") 1 else sqrt((1 - sum((a / n)^2)) * (1 - sum((cc / n)^2)))
      b <- bvd_bounds(m, bvd_tau(ty))
      expect_identical(b$method, "frechet")
      for (part in list(b$probability, b$count)) {
        expect_identical(unname(part$status), c("optimal", "optimal"))
        expect_equal(c(part$lower, part$upper), c(ref_T(fr$lower / n), ref_T(fr$upper / n)) / den,
                     tolerance = 1e-12)
        expect_equal(c(part$outer_lower, part$outer_upper), c(part$lower, part$upper))
      }
      # the Frechet tables are tables of counts, so the enumeration attains both ends
      expect_equal(range(Tv) / den, c(b$count$lower, b$count$upper), tolerance = 1e-12)
      expect_equal(b$count$table_upper, fr$upper)
    }
  }
  # an empty list of held coefficients is nothing held
  b <- bvd_bounds(bvd_margins(u3, u3), bvd_tau(), given = list())
  expect_identical(b$method, "frechet")
  expect_equal(c(b$probability$lower, b$probability$upper), c(-2 / 3, 2 / 3), tolerance = 1e-12)
})

#################### ONE VARIABLE BINARY: THE LINEAR PROGRAMS ####################

test_that("independent reference: with a binary variable the range equals the range over the vertices", {
  p <- c(0.4, 0.6); q <- c(0.25, 0.35, 0.4)
  m <- bvd_margins(p, q)
  V <- ref_vertices(p, q)
  Tv <- apply(V, 1L, function(z) ref_T(matrix(z, 2)))
  b <- bvd_bounds(m, bvd_tau())
  expect_equal(c(b$probability$lower, b$probability$upper), range(Tv), tolerance = 1e-12)
  # rho held in an interval: E[XY] between two limits, as two rows of the vertex enumeration
  x <- 1:2; y <- 1:3
  mx <- sum(x * p); my <- sum(y * q); sx <- sqrt(sum((x - mx)^2 * p)); sy <- sqrt(sum((y - my)^2 * q))
  lim <- c(0.1, 0.3)
  gxy <- as.vector(outer(x, y))
  lo <- lim[1] * sx * sy + mx * my; hi <- lim[2] * sx * sy + mx * my
  V2 <- ref_vertices(p, q, rbind(gxy, -gxy), c(lo, -hi))
  Tv2 <- apply(V2, 1L, function(z) ref_T(matrix(z, 2)))
  for (ty in c("a", "b")) {
    den <- if (ty == "a") 1 else sqrt((1 - sum(p^2)) * (1 - sum(q^2)))
    b2 <- bvd_bounds(m, bvd_tau(ty), given = "rho", at = lim)
    expect_identical(b2$method, "linear")
    expect_identical(unname(b2$probability$status), c("optimal", "optimal"))
    expect_equal(c(b2$probability$lower, b2$probability$upper), range(Tv2) / den, tolerance = 1e-9)
    expect_equal(ref_T(b2$probability$table_upper) / den, b2$probability$upper, tolerance = 1e-9)
    expect_null(b2$probability$search)
  }
  # the same with the binary variable in the columns and a zero category in the rows
  bt <- bvd_bounds(bvd_margins(c(q, 0), p), bvd_tau(), given = "rho", at = lim)
  expect_identical(bt$method, "linear")
  expect_equal(c(bt$probability$lower, bt$probability$upper), range(Tv2), tolerance = 1e-9)
})

test_that("independent reference: with a binary variable the count range equals complete enumeration", {
  N <- matrix(c(3, 1, 2, 2, 1, 3), 2)                 # 2 by 3, n = 12
  a <- rowSums(N); cc <- colSums(N); n <- sum(N)
  Tm <- enum_tables_margins(a, cc)
  cross <- drop(Tm %*% as.vector(outer(1:2, 1:3)))    # the statistic of rho: sum x y N
  keep <- cross == sum(outer(1:2, 1:3) * N)
  Tv <- ref_T_rows(Tm[keep, , drop = FALSE], 2L, n)
  den <- sqrt((1 - sum((a / n)^2)) * (1 - sum((cc / n)^2)))
  for (ty in c("a", "b")) {
    d <- if (ty == "a") 1 else den
    b <- bvd_bounds(N, bvd_tau(ty), given = "rho")    # rho held at its value in the table
    expect_identical(unname(b$count$status), c("optimal", "optimal"))
    expect_equal(c(b$count$lower, b$count$upper), range(Tv) / d, tolerance = 1e-12)
    expect_true(all(b$count$table_lower == round(b$count$table_lower)))
    # the count range lies inside the distribution range
    expect_true(b$probability$lower <= b$count$lower + 1e-9 && b$count$upper <= b$probability$upper + 1e-9)
    expect_equal(b$observed, bvd_value(N, bvd_tau(ty)))
  }
})

#################### THE BRANCH AND BOUND ####################

# The twelve exact ends of six 3 by 3 problems, as fractions computed in
# rational arithmetic without a solver. The held condition is a kernel g held
# in [lo, hi] (g = 1{i = j} for the trace, g = i j for the sum of products).
exact_cases <- list(
  list(a = c(4, 4, 4), b = c(4, 4, 4), g = "trace", lim = c(2 / 5, 3 / 5), ends = c(-8 / 15, 21 / 50)),
  list(a = c(4, 4, 4), b = c(4, 4, 4), g = "xy", lim = c(58 / 15, 62 / 15), ends = c(-278 / 2025, 278 / 2025)),
  list(a = c(5, 4, 3), b = c(3, 4, 5), g = "trace", lim = c(1 / 3, 1 / 2), ends = c(-47 / 72, 121 / 288)),
  list(a = c(5, 4, 3), b = c(3, 4, 5), g = "xy", lim = c(19 / 5, 121 / 30), ends = c(-113 / 600, 2389 / 16200)),
  list(a = c(6, 3, 3), b = c(4, 4, 4), g = "trace", lim = c(1 / 3, 1 / 2), ends = c(-11 / 24, 29 / 72)),
  list(a = c(6, 3, 3), b = c(4, 4, 4), g = "xy", lim = c(203 / 60, 217 / 60), ends = c(-1307 / 8100, 1307 / 8100)))
kern <- list(trace = bvd_custom(function(x, y) 1 * (x == y), label = "trace"),
             xy = bvd_custom(function(x, y) x * y, label = "sum of products"))

test_that("independent reference: the twelve exact ends lie inside the computed bounds, to tol", {
  tol <- 1e-8
  for (cs in exact_cases) {
    m <- bvd_margins(cs$a, cs$b, type = "probability")
    b <- bvd_bounds(m, bvd_tau(), given = kern[[cs$g]], at = cs$lim, tol = tol)
    P <- b$probability; s <- P$search
    expect_identical(b$method, "branch_and_bound")
    expect_identical(unname(P$status), c("gap_met", "gap_met"))
    expect_true(all(s$gap <= tol))
    for (e in 1:2) {
      expect_true(encloses(cs$ends[e], s$inner[e], s$outer[e], s$end[e]))
      expect_lt(abs(s$inner[e] - cs$ends[e]), tol + 1e-9)
      expect_lt(abs(s$outer[e] - cs$ends[e]), tol + 1e-9)
      expect_lte(s$violation[e], 1e-9)
    }
    # the fields of version 0.2.0: values at the tables returned, which have the margins
    # and meet the held condition
    expect_equal(c(P$lower, P$upper), s$inner)
    expect_equal(c(P$outer_lower, P$outer_upper), s$outer)
    for (tab in list(P$table_lower, P$table_upper)) {
      expect_equal(rowSums(tab), cs$a / sum(cs$a), tolerance = 1e-8)
      expect_equal(colSums(tab), cs$b / sum(cs$b), tolerance = 1e-8)
      expect_true(all(tab >= 0))
    }
    expect_equal(ref_T(P$table_upper), P$upper, tolerance = 1e-12)
    expect_true(all(c(P$held_lower, P$held_upper) >= cs$lim[1] - 1e-8 &
                      c(P$held_lower, P$held_upper) <= cs$lim[2] + 1e-8))
  }
})

test_that("independent reference: the same ends through kappa and rho held, and for count margins", {
  # for margins (4, 4, 4) both ways, kappa in [0.1, 0.4] is the trace in [2/5, 3/5] and rho in
  # [-0.2, 0.2] is the sum of products in [58/15, 62/15] (mean 2, variance 2/3 for each)
  m <- bvd_margins(c(4, 4, 4), c(4, 4, 4))
  for (cs in list(list("kappa", c(0.1, 0.4), exact_cases[[1]]$ends),
                  list("rho", c(-0.2, 0.2), exact_cases[[2]]$ends))) {
    b <- bvd_bounds(m, bvd_tau(), given = cs[[1]], at = cs[[2]])
    s <- b$probability$search
    expect_identical(s$status, c("gap_met", "gap_met"))
    for (e in 1:2) expect_true(encloses(cs[[3]][e], s$inner[e], s$outer[e], s$end[e]))
    # tables of counts with a side condition and no binary variable: not computed, a note says so
    expect_null(b$count)
    expect_match(paste(b$notes, collapse = " "), "not computed when neither variable has two")
  }
})

test_that("independent reference: tau-b by the branch and bound, with tol in its units", {
  cs <- exact_cases[[4]]
  p <- cs$a / sum(cs$a); q <- cs$b / sum(cs$b)
  den <- sqrt((1 - sum(p^2)) * (1 - sum(q^2)))
  tol <- 1e-5
  b <- bvd_bounds(bvd_margins(cs$a, cs$b, type = "probability"), bvd_tau("b"),
                  given = kern[[cs$g]], at = cs$lim, tol = tol)
  s <- b$probability$search
  expect_identical(s$status, c("gap_met", "gap_met"))
  expect_true(all(s$gap <= tol))                       # the gap in units of tau-b
  for (e in 1:2) expect_true(encloses(cs$ends[e] / den, s$inner[e], s$outer[e], s$end[e]))
  expect_equal(b$probability$upper, ref_T(b$probability$table_upper) / den, tolerance = 1e-12)
})

test_that("independent reference: the badly scaled held row gives the exact range [-5/18, -2/9]", {
  # Uniform margins of three categories, with the kernel 1e10 (i - 1) + 1{i = j} held at
  # 1e10: since E[X - 1] = 1, this is the trace held at 0. A table with zero diagonal and
  # these margins is a mixture of the two cyclic tables C1 and C2, and T along the segment
  # is a quadratic in the weight t, whose extremes on [0, 1] are computed here.
  C1 <- matrix(c(0, 0, 1, 1, 0, 0, 0, 1, 0), 3) / 3
  C2 <- t(C1)
  Tt <- function(t) ref_T(t * C1 + (1 - t) * C2)
  qa <- 2 * (Tt(1) + Tt(0) - 2 * Tt(0.5)); qb <- Tt(1) - Tt(0) - qa; qc <- Tt(0)
  cand <- c(0, 1, if (qa != 0) min(1, max(0, -qb / (2 * qa))))
  vals <- qa * cand^2 + qb * cand + qc
  exact <- range(vals)
  expect_equal(exact, c(-5 / 18, -2 / 9), tolerance = 1e-14)
  bad <- bvd_custom(function(x, y) 1e10 * (x - 1) + (x == y), label = "badly scaled")
  small <- bvd_custom(function(x, y) 1e-12 * (x == y), label = "small trace")
  # With the margins stored as fl(1/3), E[X - 1] is 1 - 2^-54, so the trace is held at
  # 1e10 * 2^-54 = 5.6e-7, not 0, and removing the row effect 1e10 (i - 1) carries a
  # rounding error of that size: the problem is unresolved, with its message (repair of
  # 2026-11-22). With count margins the shift is exact and the range is the one above.
  bu <- bvd_bounds(bvd_margins(u3, u3), bvd_tau(), given = bad, at = 1e10)
  expect_identical(bu$probability$search$status, c("unresolved", "unresolved"))
  expect_match(paste(bu$notes, collapse = " "), "row or column effect too large")
  for (cs in list(list(bad, 1e10, bvd_margins(c(4, 4, 4), c(4, 4, 4))),
                  list(small, 0, bvd_margins(u3, u3)), list(kern$trace, 0, bvd_margins(u3, u3)))) {
    b <- bvd_bounds(cs[[3]], bvd_tau(), given = cs[[1]], at = cs[[2]])
    s <- b$probability$search
    expect_identical(s$status, c("gap_met", "gap_met"))
    for (e in 1:2) expect_true(encloses(exact[e], s$inner[e], s$outer[e], s$end[e]))
    # the returned tables have a zero diagonal, to the solver's tolerance
    for (tab in list(b$probability$table_lower, b$probability$table_upper)) expect_lt(sum(diag(tab)), 1e-8)
  }
})

test_that("consistency: several held coefficients and printed values, against enumerated tables", {
  # margins (3, 3, 3) both ways; kappa printed as "0.2" and rho in [0, 0.5]. Every table of
  # counts that meets both conditions, divided by n, is a distribution that meets them, so
  # its T lies inside the outer bounds.
  a <- c(3, 3, 3); n <- 9
  m <- bvd_margins(a, a, type = "probability")
  b <- bvd_bounds(m, bvd_tau(), given = list("kappa", "rho"), at = list(bvd_printed("0.2"), c(0, 0.5)))
  s <- b$probability$search
  expect_identical(s$status, c("gap_met", "gap_met"))
  Tm <- enum_tables_margins(a, a)
  kap <- enum_kappa(Tm, diag(3))
  P <- Tm / n
  x <- rep(1:3, times = 3); y <- rep(1:3, each = 3)
  rho <- (drop(P %*% (x * y)) - 4) / (2 / 3)          # mean 2, variance 2/3 for each margin
  ok <- kap >= 0.15 - 1e-12 & kap <= 0.25 + 1e-12 & rho >= -1e-12 & rho <= 0.5 + 1e-12
  expect_gt(sum(ok), 0)
  Tv <- ref_T_rows(Tm[ok, , drop = FALSE], 3L, n)
  expect_true(all(Tv >= s$outer[1] - 1e-9 & Tv <= s$outer[2] + 1e-9))
  # the tables returned meet both conditions, in the units of each coefficient
  for (h in list(b$probability$held_lower, b$probability$held_upper)) {
    expect_true(h[["kappa"]] >= 0.15 - 1e-8 && h[["kappa"]] <= 0.25 + 1e-8)
    expect_true(h[["rho"]] >= -1e-8 && h[["rho"]] <= 0.5 + 1e-8)
  }
})

test_that("consistency: count margins with a side condition, against complete enumeration", {
  a <- c(3, 2, 2); cc <- c(2, 2, 3); n <- 7
  m <- bvd_margins(a, cc)
  b <- bvd_bounds(m, bvd_tau(), given = "agreement", at = c(2 / 7, 4 / 7))
  s <- b$probability$search
  expect_identical(s$status, c("gap_met", "gap_met"))
  Tm <- enum_tables_margins(a, cc)
  agree <- enum_agree(Tm, 3L)
  Tv <- ref_T_rows(Tm[agree >= 2 & agree <= 4, , drop = FALSE], 3L, n)
  expect_true(all(Tv >= s$outer[1] - 1e-9 & Tv <= s$outer[2] + 1e-9))
  expect_null(b$count)
})

test_that("independent reference: a held condition that leaves a single table", {
  # with uniform margins, the trace is at most one, and equals one only at diag(1/3)
  one <- ref_T(diag(3) / 3)
  b <- bvd_bounds(bvd_margins(u3, u3), bvd_tau(), given = kern$trace, at = c(1, 2))
  expect_identical(b$probability$search$status, c("gap_met", "gap_met"))
  expect_equal(c(b$probability$outer_lower, b$probability$lower, b$probability$upper,
                 b$probability$outer_upper), rep(one, 4), tolerance = 1e-8)
  # the off-diagonal mass held at zero fixes every off-diagonal cell at zero: no change of
  # the table is left, and one linear program gives both ends
  offd <- bvd_custom(function(x, y) 1 * (x != y), label = "off-diagonal mass")
  b2 <- bvd_bounds(bvd_margins(u3, u3), bvd_tau(), given = offd, at = 0)
  expect_identical(b2$probability$search$status, c("gap_met", "gap_met"))
  expect_identical(b2$probability$search$nodes, c(1L, 1L))
  expect_equal(c(b2$probability$lower, b2$probability$upper), rep(one, 2), tolerance = 1e-12)
  # with tables = "probability", count margins give no note about tables of counts
  b3 <- bvd_bounds(bvd_margins(c(4, 4, 4), c(4, 4, 4)), bvd_tau(), given = "kappa", at = c(0.1, 0.4),
                   tables = "probability")
  expect_null(b3$count)
  expect_false(any(grepl("Tables of counts", b3$notes)))
})

#################### INTERRUPTIONS AND AN EMPTY SET ####################

test_that("consistency: a time limit and a node limit stop the search without an error", {
  cs <- exact_cases[[1]]
  m <- bvd_margins(cs$a, cs$b, type = "probability")
  # a time limit that is over before the first node: no bounds
  bt <- bvd_bounds(m, bvd_tau(), given = kern$trace, at = cs$lim, timeout = 1e-9)
  expect_identical(bt$probability$search$status, c("time_limit", "time_limit"))
  expect_true(all(is.na(c(bt$probability$lower, bt$probability$upper,
                          bt$probability$outer_lower, bt$probability$outer_upper))))
  expect_output(print(bt), "no bound found, time_limit")
  # one node: the upper end needs more, so it stops with the bounds of its root
  bn <- bvd_bounds(m, bvd_tau(), given = kern$trace, at = cs$lim, node_limit = 1)
  s <- bn$probability$search
  expect_identical(s$status[2], "node_limit")
  expect_identical(s$nodes[2], 1L)
  expect_true(is.finite(s$inner[2]) && is.finite(s$outer[2]) && s$gap[2] > 1e-8)
  expect_true(encloses(cs$ends[2], s$inner[2], s$outer[2], "upper"))
  expect_match(paste(bn$notes, collapse = " "), "limit on the nodes")
  expect_output(print(bn), "node_limit")
  expect_error(bvd_bounds(m, bvd_tau(), given = kern$trace, at = cs$lim, node_limit = 0), "node_limit")
})

test_that("independent reference: a side condition that no distribution meets gives infeasible at both ends", {
  # exact agreement cannot exceed one
  b <- bvd_bounds(bvd_margins(u3, u3), bvd_tau(), given = "agreement", at = 1.5)
  expect_identical(unname(b$probability$status), c("infeasible", "infeasible"))
  expect_true(all(is.na(c(b$probability$lower, b$probability$upper,
                          b$probability$outer_lower, b$probability$outer_upper))))
  expect_output(print(b), "none: no such distribution")
  # a zero diagonal with a first category of 0.6 on both sides: the first row needs 0.6
  # outside the first column, which holds 0.4
  b2 <- bvd_bounds(bvd_margins(c(0.6, 0.2, 0.2), c(0.6, 0.2, 0.2)), bvd_tau(), given = kern$trace, at = 0)
  expect_identical(unname(b2$probability$status), c("infeasible", "infeasible"))
  expect_true(all(is.na(c(b2$probability$outer_lower, b2$probability$outer_upper))))
})

test_that("consistency: the print method of an end computed by the branch and bound", {
  cs <- exact_cases[[1]]
  b <- bvd_bounds(bvd_margins(cs$a, cs$b), bvd_tau(), given = kern$trace, at = cs$lim)
  out <- capture.output(print(b))
  expect_true(any(grepl("outer bounds, branch and bound", out)))
  expect_true(any(grepl("lower end: outer bound", out)))
  expect_true(any(grepl("not a proof", out)))
})

#################### THE USES THAT ARE NOT OFFERED ####################

test_that("regression: each use of tau that is not offered stops with its message", {
  tab <- ms_diagnosis$winnipeg
  expect_error(bvd_bounds(tab, "kappa", given = "tau_a"), "cannot be held fixed")
  expect_error(bvd_bounds(tab, "kappa", given = list("rho", bvd_tau("b")), at = list(0.5, 0.3)),
               "cannot be held fixed")
  expect_error(bvd_region(tab, c("tau_b", "kappa")), "bvd_region\\(\\) does not offer Kendall's tau")
  expect_error(bvd_table(tab, bvd_tau(), 0.3), "bvd_table\\(\\) does not offer Kendall's tau")
  expect_error(bvd_attainable(tab, "tau_b"), "bvd_attainable\\(\\) does not offer Kendall's tau")
  expect_error(bvd_bounds(bvd_margins(c(44, 47, 35, 23), free = "column"), "tau_a"),
               "not offered with a free margin")
  expect_error(bvd_bounds(tab, "tau_b", given = "rho", tables = "count"),
               "computed only when one variable has two occupied categories")
  expect_error(bvd_superadditive("tau_a", 3), "not linear in the table")
  expect_error(bvd_bounds(bvd_margins(c(0, 1), c(0.5, 0.5)), "tau_b"), "tau-b is not defined")
})

#################### REPAIRS AFTER THE REVIEW OF 2026-11-22 ####################

test_that("regression: a held coefficient below the old zeroing threshold is kept (review 2.1)", {
  # Kernel 2^40 (i - 1) + 1{i = j = 1} + 1{(1, 2)} / 64. With P23 = P31 = P32 = 0 (the
  # last two conditions) and the margins, the first condition is P11 + P12 / 64 = 65/512
  # exactly, so P11 = 1/8 and the only distribution is the table P below, whose tau-a
  # is 5/16 and tau-b 0.4879500364742666 (counted pair by pair, ref_T). The old
  # reduction set 1/64 to zero, below 64 eps 2^41 = 1/32, and excluded P.
  px <- c(3, 2, 3) / 8; py <- c(2, 2, 4) / 8; base <- diag(3)
  G <- 2^40 * (row(base) - 1) + diag(c(1, 0, 0)) + (row(base) == 1 & col(base) == 2) / 64
  mask <- rbind(c(0, 0, 0), c(0, 0, 1), c(1, 1, 0)); J <- 1 * (row(base) == 1 & col(base) == 3)
  P <- rbind(c(1/8, 1/8, 1/8), c(1/8, 1/8, 0), c(0, 0, 3/8))
  expect_identical(sum(P * G), 2^40 + 1/8 + 1/512)
  ref <- c(tau_a = ref_T(P), tau_b = ref_T(P) / sqrt((1 - sum(px^2)) * (1 - sum(py^2))))
  expect_identical(ref[["tau_a"]], 5 / 16)
  expect_equal(ref[["tau_b"]], 0.4879500364742666, tolerance = 1e-15)
  given <- list(bvd_custom(G), bvd_custom(mask + J), bvd_custom(J))
  at <- list(2^40 + 1/8 + 1/512, 1/8, 1/8)
  for (tol in c(1e-8, 1e-12)) for (type in c("tau_a", "tau_b")) {
    b <- bvd_bounds(bvd_margins(px, py), type, given, at, node_limit = 1, tol = tol)$probability
    expect_true(b$outer_lower <= ref[[type]] && ref[[type]] <= b$outer_upper)
    expect_lt(b$outer_upper - b$outer_lower, 1e-8)
  }
})

test_that("regression: the same kernel no longer gives a false infeasible (review 2.2)", {
  # P has P11 = 1/8 and meets both conditions exactly; its tau-a is 11/32
  P <- rbind(c(1, 1, 0), c(1, 0, 1), c(0, 1, 3)) / 8
  J <- 1 * (row(P) == 1 & col(P) == 1)
  G <- 2^40 * (row(P) - 1) + J + (row(P) == 1 & col(P) == 2) / 64
  expect_identical(ref_T(P), 11 / 32)
  b <- bvd_bounds(bvd_margins(rowSums(P), colSums(P)), "tau_a", list(bvd_custom(G), bvd_custom(J)),
                  list(sum(G * P), sum(J * P)))$probability
  expect_false(any(b$status == "infeasible"))
  expect_true(b$outer_lower <= 11 / 32 && 11 / 32 <= b$outer_upper)
})

test_that("regression: tau-b with a variable constant up to the tolerance is unresolved (review 2.6)", {
  # agreement 1 forces the diagonal, whose tau-b is 1; the old lower end was gap_met
  # near -5.8e-11
  e <- 2^-35; p <- c(1 - 2 * e, e, e)
  b <- bvd_bounds(bvd_margins(p, p), "tau_b", "agreement", at = 1, node_limit = 1)
  expect_identical(b$probability$search$status, c("unresolved", "unresolved"))
  expect_true(all(is.na(c(b$probability$lower, b$probability$upper,
                          b$probability$outer_lower, b$probability$outer_upper))))
  expect_match(paste(b$notes, collapse = " "), "constant up to the tolerance")
  expect_match(paste(b$notes, collapse = " "), "no `tol` resolves them")
  # the same with one binary variable, by the linear programs (the old lower end was
  # "optimal" at -2.9e-11)
  p2 <- c(1 - e, e)
  b2 <- bvd_bounds(bvd_margins(p2, p2), "tau_b", "agreement", at = 1)
  expect_identical(unname(b2$probability$status), c("unresolved", "unresolved"))
  # with nothing held, the Frechet tables give the true ends: 1, and at the lower table
  # (the rare categories against the common one) four discordant pairs of cells of
  # probability e^2 each, T = -8 e^2, over the divisor 4 e - 6 e^2: -2 e / (1 - 1.5 e)
  b0 <- bvd_bounds(bvd_margins(p, p), "tau_b")$probability
  expect_equal(b0$upper, 1, tolerance = 1e-14)
  expect_equal(b0$lower, -2 * e / (1 - 1.5 * e), tolerance = 1e-12)
  # at the limit C * 2 * (4 tol + 1e-9) = 8.2e-6 for tol = 1e-8: d = 4e-6 is refused, and a
  # smaller tol, whose limit 2.8e-7 lies below d, lets the search run
  p3 <- c(1 - 2e-6, 1e-6, 1e-6)
  expect_identical(bvd_bounds(bvd_margins(p3, p3), "tau_b", "agreement", at = 1)$probability$search$status,
                   c("unresolved", "unresolved"))
  expect_match(paste(bvd_bounds(bvd_margins(p3, p3), "tau_b", "agreement", at = 1)$notes, collapse = " "),
               "a smaller `tol` may resolve them")
  s3 <- bvd_bounds(bvd_margins(p3, p3), "tau_b", "agreement", at = 1, tol = 1e-10, node_limit = 2)$probability$search
  expect_false(any(s3$status == "unresolved"))
  expect_true(s3$outer[1] <= 1 + 1e-8 && 1 - 1e-8 <= s3$outer[2])
  # tau-a is not affected
  expect_false(any(bvd_bounds(bvd_margins(p, p), "tau_a", "agreement", at = 1, node_limit = 1)$probability$search$status
                   == "unresolved"))
})

test_that("regression: the tie factors keep rare categories after a dominant one (review 2.7)", {
  # a diagonal law has tau-b exactly 1, in either order of the categories
  e <- 2^-100
  for (p in list(c(1, e, e), c(e, e, 1))) {
    expect_identical(bvd_value(diag(p), "tau_b"), 1)
    expect_identical(bvd_bounds(diag(p), "tau_b")$probability$upper, 1)
  }
  # tie factors of 2^-549: their product underflows, their square roots do not
  P <- diag(c(1, 2^-550))
  untied <- 2 * 2^-550 / (1 + 2^-550)^2
  expect_equal(bvd_value(P, "tau_b"), untied / (sqrt(untied) * sqrt(untied)), tolerance = 1e-15)
  expect_equal(bvd_value(P[2:1, 2:1], "tau_b"), 1, tolerance = 1e-15)
  # T and the tie factors by exclusive sums agree with the double sum on random tables
  set.seed(20261123)
  for (rep in 1:20) {
    P <- matrix(stats::rexp(12)^4, 3, 4); P <- P / sum(P)
    expect_equal(BVDdep:::.tau_T(P), ref_T(P), tolerance = 1e-13)
    p <- rowSums(P)
    expect_equal(BVDdep:::.tau_ties(p), 2 * sum(outer(p, p)[upper.tri(diag(3))]), tolerance = 1e-14)
  }
})

test_that("regression: a held value that underflows in kernel units stops (review 2.5)", {
  p <- c(1/4, 1/4, 1/2); m <- bvd_margins(p, p)
  g <- bvd_custom(diag(c(2^-1074, 0, 0)), affine = c(0, 2^1023))
  offd <- bvd_custom(1 - diag(3))
  expect_error(bvd_bounds(m, "tau_a", given = list(g, offd), at = list(2^-53, 0), tol = 1e-18),
               "leave the normal range of double precision")
  expect_error(bvd_value(diag(p), g), "leave the normal range of double precision")
  # the same condition with the kernel and the slope rescaled together: the diagonal
  # table, whose tau-a is 2 sum_{i < j} p_i p_j = 5/8
  g2 <- bvd_custom(diag(c(1, 0, 0)), affine = c(0, 2^-51))
  b <- bvd_bounds(m, "tau_a", given = list(g2, offd), at = list(2^-53, 0), tol = 1e-12)$probability
  expect_equal(c(b$outer_lower, b$outer_upper), c(5 / 8, 5 / 8), tolerance = 1e-12)
  expect_identical(bvd_value(diag(p), g2), 2^-53)
})

test_that("regression: node_limit and timeout are validated (review 2.9)", {
  m <- bvd_margins(u3, u3)
  expect_error(bvd_bounds(m, "tau_a", "agreement", at = 1/3, node_limit = 1.5, timeout = Inf),
               "one whole number of at least 1")
  for (bad in list(0, -1, NA_real_, c(1, 2), "10")) {
    expect_error(bvd_bounds(m, "tau_a", "agreement", at = 1/3, timeout = bad), "`timeout` must be one positive number")
  }
  s <- bvd_bounds(m, "tau_a", "agreement", at = 1/3, node_limit = 1, tol = 1e-10)$probability$search
  expect_true(all(s$nodes <= 1L))
  expect_no_error(bvd_bounds(m, "tau_a", "agreement", at = 1/3, node_limit = Inf, timeout = Inf))
})

test_that("regression: an infeasible first solve that the deadline leaves unconfirmed is a time limit", {
  # mocked solver: every solve reports "infeasible" after 50 ms. With 10 ms left, the
  # confirming solve without the presolve cannot be made, so the program is "time", not
  # "infeasible" (which would drop a node); with time enough, both solves agree.
  calls <- 0L
  testthat::local_mocked_bindings(.highs_run = function(mod, options) {
    calls <<- calls + 1L
    stopifnot(is.null(options$time_limit) || options$time_limit > 0)
    Sys.sleep(0.05); list(status = 8L)
  }, .package = "BVDdep")
  lp <- function(deadline) BVDdep:::.tau_lp(1, 0, 1, matrix(1, 1, 1), 0, 1, deadline)
  expect_identical(lp(proc.time()[["elapsed"]] + 0.01)$kind, "time")
  expect_identical(calls, 1L)
  calls <- 0L
  expect_identical(lp(proc.time()[["elapsed"]] + 10)$kind, "infeasible")
  expect_identical(calls, 2L)
  expect_identical(lp(proc.time()[["elapsed"]] - 1)$kind, "time")
})

test_that("regression: ordinary tau problems keep the results of the version before the repairs", {
  # rho and kappa held in the middle tenth of their ranges (as in the study of the
  # computing paper), node_limit 300, tol 1e-8: outer and inner bounds of BVDdep 0.3.1
  # before the repairs of 2026-11-22, run on that day
  binom3 <- stats::dbinom(0:3, 3, 0.5)
  cases <- list(
    list(binom3, binom3, "tau_b", "kappa", c(0.12727272727272737, 0.41818181818181827),
         c(-0.5636363670988811, 0.70909091647086153, -0.5636363636363636, 0.70909090909090899)),
    list(c(4, 3, 2) / 9, c(2, 3, 4) / 9, "tau_a", "rho", c(-0.279999999999999916, 0.079999999999999988),
         c(-0.20370370886572758, 0.15432098869437588, -0.20370370364014739, 0.15432098765432117)))
  for (cs in cases) {
    b <- bvd_bounds(bvd_margins(cs[[1]], cs[[2]]), cs[[3]], cs[[4]], at = list(cs[[5]]),
                    node_limit = 300, timeout = Inf, tol = 1e-8)$probability
    expect_identical(b$search$status, c("gap_met", "gap_met"))
    expect_equal(c(b$outer_lower, b$outer_upper, b$lower, b$upper), cs[[6]], tolerance = 1e-10)
  }
})
