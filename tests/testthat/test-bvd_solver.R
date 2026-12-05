# The solver layer is internal; these tests reach it with `:::` on purpose.

test_that("statuses: optimal, infeasible, and a checked table", {
  m <- bvd_margins(winnipeg)
  s <- BVDdep:::.bvd_solve("max", as.vector(diag(4)), m, integer = TRUE)
  expect_identical(s$status, "optimal")
  expect_margins(s$table, m)
  expect_equal(s$objval, 109)
  rows <- list(mat = matrix(as.vector(diag(4)), 1), dir = "=", rhs = 148, tol = 0)
  s <- BVDdep:::.bvd_solve("max", as.vector(diag(4)), m, rows = rows, integer = TRUE)
  expect_identical(s$status, "infeasible")
  expect_null(s$table)
})

test_that("missing coefficients are rejected before the solver sees them", {
  m <- bvd_margins(winnipeg)
  obj <- as.vector(diag(4)); obj[3] <- NA
  expect_error(BVDdep:::.bvd_solve("max", obj, m), "missing or infinite")
  expect_error(bvd_bounds(winnipeg, bvd_custom(function(x, y) ifelse(x == 2, NA, x * y))),
               "missing or infinite")
})

test_that("a margin too small for the solver is unresolved, never a wrong bound", {
  # with margins (1e-12, 1 - 1e-12) the solver returns a zero cell where the answer is
  # 1e-12; the relative check on each margin catches it
  e <- 1e-12
  m <- bvd_margins(c(e, 1 - e), c(e, 1 - e))
  b <- bvd_bounds(m, "rho")
  if (b$probability$status[["upper"]] == "optimal") {
    expect_equal(b$probability$upper, 1, tolerance = 1e-6)
  } else {
    expect_identical(b$probability$status[["upper"]], "unresolved")
    expect_true(is.na(b$probability$upper))
  }
})

test_that("count margins are used as entered", {
  # n * (count / n) is not exactly the count; the solver must get the counts
  m <- bvd_margins(new_orleans)
  mod <- BVDdep:::.build_model("min", rep(0, 16), m, NULL, TRUE, 0L, numeric(0))
  expect_identical(mod$rhs, c(8, 18, 22, 21, 11, 29, 11))
  expect_identical(nrow(mod$mat), 7L)         # one redundant column row left out
})

test_that("a time limit that ends the search gives no bound", {
  # two side conditions on a 10 by 10 table of 3,000 subjects (a hard case for the
  # solver): whatever the solver does within one second, the result is either
  # an optimum with a checked table or an unresolved end without a value
  set.seed(287141)
  N <- matrix(rpois(100, 30), 10, 10)
  dist <- bvd_custom(function(x, y) abs(x - y), label = "mean absolute distance")
  b <- bvd_bounds(N, dist, given = list("rho", "agreement"), timeout = 1)
  for (end in c("lower", "upper")) {
    st <- b$count$status[[end]]
    expect_true(st %in% c("optimal", "unresolved"))
    if (st == "unresolved") expect_true(is.na(b$count[[end]]))
  }
  expect_identical(unname(b$probability$status), c("optimal", "optimal"))
})

test_that("the model is normalized: forced-zero cells, origins and units cannot change the answer", {
  # a huge kernel value in a cell that must be empty used to wipe out the other values
  m <- bvd_margins(diag(c(1, 1, 0)))
  g <- bvd_custom(diag(c(1, 1, 2e12)))
  z <- bvd_bounds(m, g)
  expect_identical(c(z$probability$lower, z$probability$upper, z$count$lower, z$count$upper), c(0, 1, 0, 1))
  z <- bvd_bounds(m, "agreement", given = g)             # the table given is a witness
  expect_identical(unname(c(z$probability$status, z$count$status)), rep("optimal", 4))
  expect_equal(c(z$probability$lower, z$count$upper), c(1, 1))
  # row and column effects of an objective are constants on fixed margins
  obj <- as.vector(outer(1e9 * (1:4), 1e6 * (1:4), "+") + diag(4))
  mod <- BVDdep:::.build_model("max", obj, bvd_margins(winnipeg), NULL, TRUE, 0L, numeric(0))
  expect_true(max(mod$objective) <= 2)                    # the effects are gone from the model
  s <- BVDdep:::.bvd_solve("max", obj, bvd_margins(winnipeg), integer = TRUE)
  expect_identical(s$status, "optimal")
  expect_identical(sum(diag(s$table)), 109)               # the most agreeing subjects
})

test_that("statuses of the solver are mapped as documented (mocked solver)", {
  m <- bvd_margins(winnipeg)
  feasible <- as.vector(winnipeg)
  fake <- function(status, point = NULL, bound = NA_real_) {
    list(status = status, status_message = "mocked", primal_solution = point,
         info = list(primal_solution_status = if (is.null(point)) "None" else "Feasible",
                     mip_dual_bound = bound))
  }
  calls <- 0L
  # a time limit without a table: unresolved, no table, one call only
  testthat::local_mocked_bindings(.highs_run = function(mod, options) { calls <<- calls + 1L; fake(13L) },
                                  .package = "BVDdep")
  s <- BVDdep:::.bvd_solve("max", as.vector(diag(4)), m, integer = TRUE)
  expect_identical(s$status, "unresolved"); expect_null(s$table); expect_identical(calls, 1L)
  # a time limit with an incumbent: a checked table, but still unresolved
  testthat::local_mocked_bindings(.highs_run = function(mod, options) fake(13L, feasible),
                                  .package = "BVDdep")
  s <- BVDdep:::.bvd_solve("max", as.vector(diag(4)), m, integer = TRUE)
  expect_identical(s$status, "unresolved"); expect_identical(sum(diag(s$table)), 64)
  # an indefinite status is retried, twice at most
  calls <- 0L
  testthat::local_mocked_bindings(.highs_run = function(mod, options) { calls <<- calls + 1L; fake(15L) },
                                  .package = "BVDdep")
  s <- BVDdep:::.bvd_solve("max", as.vector(diag(4)), m, integer = TRUE)
  expect_identical(s$status, "unresolved"); expect_identical(calls, 3L)
  # "optimal" with a table whose value is not the proved bound: unresolved
  testthat::local_mocked_bindings(.highs_run = function(mod, options) fake(7L, feasible, bound = 109),
                                  .package = "BVDdep")
  s <- BVDdep:::.bvd_solve("max", as.vector(diag(4)), m, integer = TRUE)
  expect_identical(s$status, "unresolved")
  expect_match(s$message, "differs from the bound")
  # an error inside the solver is an unresolved program, not an R error
  testthat::local_mocked_bindings(.highs_run = function(mod, options) fake(NA_integer_),
                                  .package = "BVDdep")
  expect_identical(BVDdep:::.bvd_solve("max", as.vector(diag(4)), m)$status, "unresolved")
})

test_that("regression: a nonnegative combination held at zero forces its cells to zero, fixed margins", {
  # Uniform margins on three categories; held 1e-13 * P12 + P33 = 0. Every cell
  # is nonnegative and both coefficients are positive, so P12 = P33 = 0 on
  # every distribution that meets the condition: the largest P12 is 0.
  # Version 0.2.0 set 1e-13 to zero and returned 1/3 as optimal.
  m <- bvd_margins(rep(1 / 3, 3), rep(1 / 3, 3))
  H <- G <- matrix(0, 3, 3); H[1, 2] <- 1; G[1, 2] <- 1e-13; G[3, 3] <- 1
  b <- bvd_bounds(m, bvd_custom(H), given = bvd_custom(G), at = 0, tables = "probability")
  expect_identical(unname(b$probability$status), c("optimal", "optimal"))
  expect_identical(c(b$probability$lower, b$probability$upper), c(0, 0))
  expect_identical(b$probability$table_upper[1, 2], 0)
  expect_identical(b$probability$table_upper[3, 3], 0)
  # a condition that forces an occupied row to be empty: no distribution
  G2 <- matrix(0, 3, 3); G2[1, ] <- 1e-13
  b2 <- bvd_bounds(m, bvd_custom(H), given = bvd_custom(G2), at = 0, tables = "probability")
  expect_identical(unname(b2$probability$status), c("infeasible", "infeasible"))
  # the same small coefficient in an interior condition is kept, and the
  # solver cannot represent it: unresolved, never an end that ignores it
  b3 <- bvd_bounds(m, bvd_custom(H), given = bvd_custom(G), at = c(0.1, 0.2), tables = "probability")
  expect_identical(unname(b3$probability$status), c("unresolved", "unresolved"))
})

# ---- repairs after the review of 2026-11-22 ----

test_that("regression: a reduced coefficient computed without rounding is kept, below the old threshold", {
  # 2 by 3, margins (1/2, 1/2) and (1/4, 1/4, 1/2), kernel rows (1, 1/64, 0) and 2^41 everywhere,
  # held at 2^40 + 65/512: the row effect removes 2^41 * 1/2 exactly and leaves
  # P11 + P12 / 64 = 65/512 with P12 in [0, 1/4], so P11 runs over [63/512, 65/512]. The
  # version before the repair set 1/64 to zero (below 64 eps 2^41 = 1/32) and returned
  # [65/512, 65/512] as optimal.
  G <- rbind(c(1, 1/64, 0), rep(2^41, 3)); H <- rbind(c(1, 0, 0), c(0, 0, 0))
  b <- bvd_bounds(bvd_margins(c(1/2, 1/2), c(1/4, 1/4, 1/2)), bvd_custom(H), bvd_custom(G),
                  at = 2^40 + 65/512)
  expect_identical(unname(b$probability$status), c("optimal", "optimal"))
  expect_equal(c(b$probability$lower, b$probability$upper), c(63, 65) / 512, tolerance = 1e-12)
})

test_that("regression: a zero limit fixes cells at zero only when the zero is exact", {
  # intercept A = 0.7 + 3 * 0.1, which rounds: held at A, the row is an equality at 0 for
  # the solver, not a face
  m <- bvd_margins(rep(1/3, 3), rep(1/3, 3))
  g <- bvd_custom(matrix(c(0.1, 0.2, 0.3, 0.2, 0.1, 0.4, 0.3, 0.2, 0.1), 3), affine = c(0.7, 3))
  bg <- BVDdep:::.bind(g, m)
  expect_false(bg$A_exact)
  rows <- BVDdep:::.rows_probability(BVDdep:::.conditions(m, g, bg$A), m)
  expect_identical(rows$rhs, 0); expect_false(rows$zero)
  expect_identical(BVDdep:::.zero_faces(rows, 1:9, 9L, 0L)$cells, integer(0))
  # an exact intercept: the face applies
  g1 <- bvd_custom(1 - diag(3))
  rows1 <- BVDdep:::.rows_probability(BVDdep:::.conditions(m, g1, 0), m)
  expect_true(rows1$zero)
  expect_setequal(BVDdep:::.zero_faces(rows1, 1:9, 9L, 0L)$cells, which(as.vector(1 - diag(3)) > 0))
})

test_that("regression: the solver never gets a time limit of zero or less (mocked solver)", {
  m <- bvd_margins(winnipeg)
  limits <- numeric(0)
  testthat::local_mocked_bindings(.highs_run = function(mod, options) {
    limits <<- c(limits, if (is.null(options$time_limit)) Inf else options$time_limit)
    Sys.sleep(0.05)
    list(status = 15L, status_message = "mocked")     # indefinite: a retry is wanted
  }, .package = "BVDdep")
  s <- BVDdep:::.bvd_solve("max", as.vector(diag(4)), m, integer = TRUE, timeout = 0.01)
  expect_identical(s$status, "unresolved")
  expect_identical(length(limits), 1L)                # no retry after the time ran out
  expect_true(all(limits > 0))
})

test_that("regression: a held rho, whose kernel the package computes with rounding, is solved as before", {
  # Problem 10 of the validation study of the computing paper. The kernel of rho is a
  # product of standardized scores, so a reduced entry that is zero mathematically comes
  # out as a tiny number from an exact subtraction; it is noise (G_err > 0), not an exact
  # entry. The first repair of 2026-11-22 kept it and left both ends unresolved. The ends
  # are those of the version before the repairs, run on that day, and they contain the
  # range 5/9 to 10/9 over the tables of counts.
  x <- matrix(c(1, 0, 0, 0, 2, 1, 1, 0, 2, 0, 0, 2), 3, 4)
  G <- matrix(c(-2, 1, -2, -1, 3, 1, -1, 1, 1, 3, -1, 2), 3, 4)
  b <- bvd_bounds(x, bvd_custom(G, label = "random whole-number kernel"), given = "rho")
  expect_identical(unname(b$probability$status), c("optimal", "optimal"))
  expect_equal(c(b$probability$lower, b$probability$upper), c(0.55555555555555491, 1.2777777777777772),
               tolerance = 1e-10)
  expect_identical(unname(b$count$status), c("optimal", "optimal"))
  expect_equal(c(b$count$lower, b$count$upper), c(5 / 9, 10 / 9), tolerance = 1e-12)
  expect_true(b$probability$lower <= b$count$lower + 1e-12 && b$count$upper <= b$probability$upper + 1e-12)
})

test_that("the error bound of each kernel: zero only for a kernel computed exactly as stated", {
  m3 <- bvd_margins(c(3, 4, 5), c(4, 4, 4)); m4 <- bvd_margins(c(3, 4, 5, 2), c(4, 4, 4, 2))
  bnd <- function(meas, m) BVDdep:::.bind(meas, m)$G_err
  expect_true(all(bnd("agreement", m3) == 0))
  expect_true(all(bnd("kappa", m3) == 0))
  expect_true(all(bnd("kappa_quadratic", m3) == 0))       # d^2 / 4: a power of two
  expect_true(any(bnd("kappa_linear", m4) > 0))           # d / 3 rounds
  expect_true(all(bnd(bvd_kappa(matrix(c(1, .5, 0, .5, 1, .5, 0, .5, 1), 3)), m3) == 0))   # dyadic weights
  expect_true(any(bnd(bvd_kappa(matrix(c(1, 1/3, 0, 1/3, 1, 1/3, 0, 1/3, 1), 3)), m3) > 0)) # 1 - 1/3 rounds
  expect_true(any(bnd("rho", m3) > 0)); expect_true(any(bnd("spearman", m3) > 0))
  expect_true(all(bnd(bvd_custom(matrix(c(0, 2^-10, 3, 1), 2)), bvd_margins(c(1, 1), c(1, 1))) == 0))
  expect_true(any(bnd(bvd_custom(matrix(c(0.1, 1e20, 0.3, 0.7), 2)), bvd_margins(c(1, 1), c(1, 1))) > 0))
})

# The tests below are constructed inputs at the limits of double precision (2026-12-04).
# Each held kernel has entries of very different sizes. At the extreme size the answer
# must be "unresolved" or a stop with a message, never a range computed from a condition
# that rounding changed, and never "infeasible" when a table exists. At a moderate size
# the same construction has its exact answer.

test_that("regression: a small entry of a held kernel that rounding hides is not dropped", {
  # Held: sum(G * P) with G12 = 17/16 beside 2^32 and -2^50, and P13 = 1/4. The second
  # condition fixes the term of 2^32, so the entry 17/16 decides the answer: P12 = 0.
  K <- E <- matrix(0, 3, 3); K[1, 3] <- 1; E[1, 2] <- 1
  m <- bvd_margins(c(1/2, 1/4, 1/4), c(1/4, 1/2, 1/4), type = "probability")
  run <- function(M, L) {
    G <- rbind(c(0, 17/16, L), rep(-M, 3), rep(-M, 3))
    bvd_bounds(m, bvd_custom(E), list(bvd_custom(G), bvd_custom(K)), list(-M/2 + L/4, 1/4))$probability
  }
  s <- run(2^50, 2^32)
  expect_identical(unname(s$status), c("unresolved", "unresolved"))
  expect_match(s$message[1], "tolerance of the condition")
  s <- run(2^20, 2^10)
  expect_identical(unname(s$status), c("optimal", "optimal"))
  expect_equal(c(s$lower, s$upper), c(0, 0), tolerance = 1e-7)
})

test_that("regression: a table that exists is not reported as infeasible", {
  # Margins of 32 subjects; the table x has both conditions, so P12 = 1/2 is attained.
  x <- rbind(c(0, 16, 8), c(4, 0, 0), c(4, 0, 0))
  K <- E <- matrix(0, 3, 3); K[1, 3] <- E[1, 2] <- 1
  m <- bvd_margins(rowSums(x), colSums(x), type = "count")
  run <- function(M, L) {
    G <- rbind(c(0, 9/8, L), rep(-M, 3), rep(-M, 3))
    bvd_bounds(m, bvd_custom(E), list(bvd_custom(G), bvd_custom(K)), list(-M/4 + L/4 + 9/16, 1/4))
  }
  s <- run(2^50, 2^32)
  expect_identical(unname(s$count$status), c("unresolved", "unresolved"))
  expect_identical(unname(s$probability$status), c("unresolved", "unresolved"))
  s <- run(2^20, 2^10)
  expect_identical(unname(s$count$status), c("optimal", "optimal"))
  expect_equal(c(s$count$lower, s$count$upper), c(0.5, 0.5), tolerance = 1e-12)
  expect_identical(unname(s$probability$status), c("optimal", "optimal"))
  expect_equal(c(s$probability$lower, s$probability$upper), c(0.5, 0.5), tolerance = 1e-7)
})

test_that("regression: a whole-number kernel whose sum over the subjects passes 2^53 is not held as exact", {
  # 20 subjects and a kernel with entries 1 and 2^50: among the five tables with the
  # margins, only the table itself has the observed kernel sum, with agreement 18/20.
  x <- rbind(c(3, 1), c(1, 15))
  s <- bvd_bounds(x, "agreement", given = bvd_custom(rbind(c(0, 1), rep(2^50, 2))), tables = "count")
  expect_identical(unname(s$count$status), c("unresolved", "unresolved"))
  expect_false(isTRUE(s$conditions[[1]]$exact))
  s <- bvd_bounds(x, "agreement", given = bvd_custom(rbind(c(0, 1), rep(2^20, 2))), tables = "count")
  expect_identical(unname(s$count$status), c("optimal", "optimal"))
  expect_equal(c(s$count$lower, s$count$upper), c(0.9, 0.9), tolerance = 1e-12)
  expect_true(s$conditions[[1]]$exact)
})

test_that("regression: a held kernel that is constant on every table is decided with its rounding error", {
  # G_ij = u_i + v_j, so sum(G * P) is the same on every table, and the value given is
  # that constant exactly. Near 2^49 the constant is computed with a rounding error of
  # 1/16, which must not turn into "infeasible".
  m <- bvd_margins(c(3/4, 1/4), c(7/16, 9/16), type = "probability")
  f <- bvd_margins(c(1/4, 9/16, 3/16), type = "probability", free = "column")
  run <- function(M, target) {
    a <- M - 5/8; b <- M - 1/2
    list(fixed = bvd_bounds(m, "agreement", given = bvd_custom(rbind(c(0, b), c(a, a + b))), at = target)$probability,
         free = bvd_bounds(f, "agreement", given = bvd_custom(matrix(rep(c(a, b, 0), 3), 3)), at = target)$probability)
  }
  s <- run(2^49, 7318349394477049 / 16)
  expect_identical(unname(s$fixed$status), c("unresolved", "unresolved"))
  expect_identical(unname(s$free$status), c("unresolved", "unresolved"))
  M <- 2^20
  s <- run(M, (M - 5/8) / 4 + 9 * (M - 1/2) / 16)
  expect_identical(unname(s$fixed$status), c("optimal", "optimal"))
  expect_equal(c(s$fixed$lower, s$fixed$upper), c(3/16, 11/16), tolerance = 1e-7)
  expect_identical(unname(s$free$status), c("optimal", "optimal"))
  expect_equal(c(s$free$lower, s$free$upper), c(0, 1), tolerance = 1e-7)
})

test_that("regression: an intercept whose product underflows stops the call", {
  # beta * c0 = -2^-1075 is not zero, and double precision rounds it to zero.
  G <- rbind(c(-2^-550, 2^-495), c(-2^-550, -2^-550))
  m <- bvd_margins(c(.5, .5), c(.5, .5), type = "probability")
  expect_error(bvd_bounds(m, bvd_custom(rbind(c(0, 1), c(0, 0))), given = bvd_custom(G, affine = c(0, 2^-525)), at = 0),
               "leaves the normal range")
})

# Further constructed inputs at the limits of double precision (2026-12-04, second set).

test_that("regression: the error of a band limit follows the order of its conversion", {
  # x = diag(6, 5); the second condition (no off-diagonal subject) leaves only x, whose
  # first held measure is exactly 3 q with q = 2^48 + 1. The limit 11 q is not a double.
  q <- 2^48 + 1
  s <- bvd_bounds(diag(c(6, 5)), "agreement",
                  list(bvd_custom(rbind(c(q, 0), c(.5, q)), affine = c(0, 3)), bvd_custom(1 - diag(2))),
                  list(3 * q, 0), tables = "count")
  expect_identical(unname(s$count$status), c("unresolved", "unresolved"))
})

test_that("regression: a margin of probabilities that sums to one is used as given", {
  # sum(G * P) = 2^50 p1 on every table, and the value held is that constant: the
  # condition excludes nothing. A margin changed in its last place made it "infeasible".
  p <- c(7/16, 9/16)
  expect_identical(bvd_margins(p, c(1/2, 1/2), type = "probability")$px, p)
  expect_identical(bvd_margins(p, type = "probability", free = "column")$px, p)
  s <- bvd_bounds(bvd_margins(p, c(1/2, 1/2), type = "probability"), "agreement",
                  given = bvd_custom(rbind(rep(2^50, 2), rep(0, 2))), at = 2^50 * p[1])$probability
  expect_identical(unname(s$status), c("optimal", "optimal"))
  expect_equal(c(s$lower, s$upper), c(1/16, 15/16), tolerance = 1e-7)
  for (M in 2^c(15, 50)) {
    s <- bvd_bounds(bvd_margins(p, type = "probability", free = "column"), "agreement",
                    given = bvd_custom(rbind(rep(M, 2), rep(0, 2))), at = M * p[1])$probability
    expect_identical(unname(s$status), c("optimal", "optimal"))
    expect_equal(c(s$lower, s$upper), c(0, 1), tolerance = 1e-7)
  }
})

test_that("regression: a user-defined measure with a large part that alpha cancels is bounded and computed", {
  # (a) g = (-2^54, -2^54; 0, 1) with alpha = 2^53: the measure is P22, from 0 to 1/2.
  # Counted from its smallest value, the kernel loses the entry 1; the value and the
  # objective use the kernel as given.
  x <- diag(c(4, 4))
  w <- bvd_custom(rbind(c(-2^54, -2^54), c(0, 1)), affine = c(2^53, 1))
  expect_identical(bvd_value(x, w), 0.5)
  s <- bvd_bounds(x, w)
  expect_identical(unname(c(s$count$status, s$probability$status)), rep("optimal", 4))
  expect_identical(c(s$count$lower, s$count$upper, s$probability$lower, s$probability$upper), c(0, 0.5, 0, 0.5))
  expect_identical(s$observed, 0.5)
  # its shifted kernel cannot give the directions of a region
  expect_error(bvd_region(x, list(w, "agreement")), "cannot be used here reliably")
  # (b) g = (0, 2^k; 1, 2^k + d) with alpha = -2^(k - 1): at margins (1/2, 1/2) the measure
  # is 1/2 + (d - 1) P22. The column effect 2^k leaves in the reduction, which rounds.
  for (k in c(20, 54)) {
    d <- if (k <= 50) 4 else 2^(k - 52)
    w <- bvd_custom(rbind(c(0, 2^k), c(1, 2^k + d)), affine = c(-2^(k - 1), 1))
    expect_identical(bvd_value(matrix(1/4, 2, 2), w), 0.5 + (d - 1) / 4)
    s <- bvd_bounds(bvd_margins(c(.5, .5), c(.5, .5), type = "probability"), w)$probability
    expect_identical(unname(s$status), c("optimal", "optimal"))
    expect_equal(c(s$lower, s$upper), c(0.5, 0.5 + (d - 1) / 2), tolerance = 1e-12)
    s <- bvd_bounds(bvd_margins(c(4, 4), c(4, 4)), w, tables = "count")$count
    expect_equal(c(s$lower, s$upper), c(0.5, 0.5 + (d - 1) / 2), tolerance = 1e-12)
  }
})
