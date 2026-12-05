# Two sets of points are the same polygon: equal in number, and each point of
# one within `tol` of a point of the other.
expect_same_vertices <- function(got, want, tol = 1e-6) {
  got <- as.matrix(got); want <- as.matrix(want)
  expect_identical(nrow(got), nrow(want))
  d <- as.matrix(dist(rbind(got, want)))[seq_len(nrow(got)), nrow(got) + seq_len(nrow(want)), drop = FALSE]
  expect_true(all(apply(d, 1, min) < tol))
  expect_true(all(apply(d, 2, min) < tol))
}
case_margins <- function(cs) if (!is.null(cs$counts)) bvd_margins(cs$counts) else bvd_margins(cs$p, cs$q)
case_measures <- function(cs) {
  if (is.null(cs$kernels)) as.list(cs$measures) else lapply(cs$kernels, bvd_custom)
}

test_that("independent reference (gate G2): regions equal the hull from the enumeration of bases", {
  ref <- fixture("04-region-vertices.rds")$cases
  for (nm in names(ref)) {
    cs <- ref[[nm]]
    m <- case_margins(cs)
    if (is.null(cs$side)) {
      reg <- bvd_region(m, case_measures(cs))
    } else {
      held <- bvd_custom(cs$side$K, label = "held kernel")
      reg <- bvd_region(m, case_measures(cs), given = held, at = cs$side$value)
    }
    expect_identical(reg$status, "optimal", info = nm)
    expect_same_vertices(reg$vertices, cs$vertices)
    expect_identical(reg$shape, if (nrow(cs$vertices) == 2) "segment" else "polygon", info = nm)
  }
})

test_that("the triangle whose axis extremes are two points is found whole", {
  X <- rbind(3 * c(0, 1, 0.6), 0); Y <- rbind(3 * c(0, 1, 0.55), 0)
  reg <- bvd_region(bvd_margins(c(1 / 3, 2 / 3), rep(1 / 3, 3)), list(bvd_custom(X), bvd_custom(Y)))
  expect_identical(reg$shape, "polygon")
  expect_same_vertices(reg$vertices, rbind(c(0, 0), c(1, 1), c(0.6, 0.55)))
})

test_that("the Winnipeg region has the stated corners", {
  reg <- bvd_region(winnipeg, c("rho", "agreement"))
  expect_identical(nrow(reg$vertices), 13L)
  expect_equal(max(reg$vertices$agreement) * 149, 109, tolerance = 1e-9)
  top <- reg$vertices[which.max(reg$vertices$agreement), ]
  expect_equal(top$rho, 0.614896, tolerance = 1e-6)
  zero <- reg$vertices[reg$vertices$agreement < 1e-12, ]
  expect_equal(sort(zero$rho), c(-0.606188, -0.071964), tolerance = 1e-6)
  # the vertices come in counterclockwise order: positive signed area
  v <- as.matrix(reg$vertices); w <- v[c(2:nrow(v), 1), ]
  expect_true(sum(v[, 1] * w[, 2] - w[, 1] * v[, 2]) > 0)
  expect_identical(reg$reference$point, c("observed", "independence"))
  expect_equal(reg$reference$rho[2], 0)
})

test_that("witness: every corner is attained by its distribution", {
  for (pair in list(c("rho", "agreement"), c("kappa_linear", "kappa_quadratic"), c("kappa", "rho"))) {
    reg <- bvd_region(new_orleans, pair, given = "kappa", at = c(0.1, 0.5))
    expect_identical(reg$status, "optimal")
    m <- bvd_margins(new_orleans)
    for (j in seq_len(nrow(reg$vertices))) {
      P <- reg$tables[[j]]
      expect_margins(P, bvd_margins(m$px, m$py))
      expect_equal(bvd_value(P, pair[1]), reg$vertices[j, 1], tolerance = 1e-9)
      expect_equal(bvd_value(P, pair[2]), reg$vertices[j, 2], tolerance = 1e-9)
      kp <- bvd_value(P, "kappa")
      expect_true(kp >= 0.1 - 1e-7 && kp <= 0.5 + 1e-7)
    }
  }
})

test_that("consistency: a vertical cut of the region is the conditional range", {
  reg <- bvd_region(winnipeg, c("rho", "agreement"))
  v <- as.matrix(reg$vertices); w <- v[c(2:nrow(v), 1), ]
  cut_at <- function(x0) {
    y <- numeric(0)
    for (j in seq_len(nrow(v))) {
      a <- v[j, ]; b <- w[j, ]
      if (min(a[1], b[1]) <= x0 && x0 <= max(a[1], b[1]) && a[1] != b[1]) {
        y <- c(y, a[2] + (b[2] - a[2]) * (x0 - a[1]) / (b[1] - a[1]))
      }
    }
    range(y)
  }
  for (x0 in c(-0.5, 0, 0.3, bvd_value(winnipeg, "rho"), 0.8)) {
    b <- bvd_bounds(winnipeg, "agreement", given = "rho", at = x0, tables = "probability")
    expect_equal(c(b$probability$lower, b$probability$upper), cut_at(x0), tolerance = 1e-7)
  }
})

test_that("consistency: mixtures of the corner distributions fall inside the polygon", {
  reg <- bvd_region(winnipeg, c("rho", "kappa"))
  v <- as.matrix(reg$vertices); w <- v[c(2:nrow(v), 1), ]
  set.seed(20261122)
  for (rep in 1:200) {
    wt <- rgamma(nrow(v), 0.5); wt <- wt / sum(wt)
    P <- Reduce(`+`, Map(`*`, reg$tables, wt))
    pt <- c(bvd_value(P, "rho"), bvd_value(P, "kappa"))
    # inside a counterclockwise polygon: to the left of every edge
    side <- (w[, 1] - v[, 1]) * (pt[2] - v[, 2]) - (w[, 2] - v[, 2]) * (pt[1] - v[, 1])
    expect_true(all(side > -1e-9))
  }
})

test_that("degenerate shapes: segment, point, empty", {
  # with scores 1..4 quadratic kappa is an affine function of rho: a segment
  reg <- bvd_region(winnipeg, c("rho", "kappa_quadratic"))
  expect_identical(reg$shape, "segment")
  expect_identical(nrow(reg$vertices), 2L)
  # with other scores it is not, and the region must not be reported as a segment
  m <- bvd_margins(rep(1 / 3, 3), rep(1 / 3, 3), scores_x = c(0, 1, 3), scores_y = c(0, 1, 3))
  reg <- bvd_region(m, c("rho", "kappa_quadratic"))
  expect_identical(reg$shape, "polygon")
  # both coefficients pinned by the side conditions: a point
  reg <- bvd_region(winnipeg, c("kappa", "kappa_quadratic"), given = list("agreement", "rho"))
  expect_identical(reg$shape, "point")
  expect_equal(unlist(reg$vertices[1, ], use.names = FALSE),
               c(bvd_value(winnipeg, "kappa"), bvd_value(winnipeg, "kappa_quadratic")))
  # one flat axis: a horizontal segment
  reg <- bvd_region(winnipeg, c("rho", "kappa"), given = "agreement")
  expect_identical(reg$shape, "segment")
  expect_equal(diff(reg$vertices$kappa), 0)
  # side conditions that cannot be met: empty
  reg <- bvd_region(winnipeg, c("rho", "agreement"), given = "kappa", at = 0.99)
  expect_identical(reg$status, "infeasible")
  expect_identical(reg$shape, "empty")
  expect_identical(nrow(reg$vertices), 0L)
  expect_output(print(reg), "Empty")
  expect_error(plot(reg), "nothing to draw")
})

test_that("the reference points say whether they meet the side conditions", {
  reg <- bvd_region(winnipeg, c("rho", "agreement"), given = "kappa_linear")
  expect_identical(reg$reference$satisfies_conditions, c(TRUE, FALSE))
  expect_output(print(reg), "does not have what is held fixed")
})

test_that("input checks, printing and plotting", {
  expect_error(bvd_region(winnipeg, "rho"), "two coefficients")
  expect_error(bvd_region(winnipeg, bvd_rho()), "two coefficients")
  reg <- bvd_region(winnipeg, c("rho", "agreement"))
  expect_output(print(reg), "polygon with 13 corners")
  f <- tempfile(fileext = ".pdf"); grDevices::pdf(f)
  expect_invisible(plot(reg))
  expect_invisible(plot(bvd_region(winnipeg, c("rho", "kappa_quadratic"))))
  grDevices::dev.off(); unlink(f)
})

test_that("a corner is not lost when a chord starts at the origin, nor when the region is moved", {
  # the first row's one subject goes to column 1, 2 or 3: corners (0,0), (-1,-1), (-0.3,-0.7)
  m <- bvd_margins(c(1, 2), c(1, 1, 1))
  X <- rbind(c(0, -3, -0.9), 0); Y <- rbind(c(0, -3, -2.1), 0)
  want <- rbind(c(0, 0), c(-1, -1), c(-0.3, -0.7))
  for (offset in c(0, 5, -7.25, 1e9)) for (sgn in c(1, -1)) {
    reg <- bvd_region(m, list(bvd_custom(X, c(offset, sgn)), bvd_custom(Y, c(offset, sgn))))
    expect_identical(reg$status, "optimal")
    expect_identical(reg$shape, "polygon")
    expect_same_vertices(sweep(as.matrix(reg$vertices), 2, offset) * sgn, want,
                         tol = 1e-6 * max(1, abs(offset)))
    expect_equal(reg$scales, c(1, 1), tolerance = 1e-9)
  }
})

test_that("invariance: the origin and unit of the scores do not change a region", {
  ref <- bvd_region(winnipeg, c("rho", "agreement"))
  for (s in list(1e5 + 1:4, 1e-6 * (1:4))) {
    reg <- bvd_region(bvd_margins(winnipeg, scores_x = s, scores_y = s), c("rho", "agreement"))
    expect_identical(reg$status, "optimal")
    expect_same_vertices(reg$vertices, ref$vertices, tol = 1e-6)
  }
})

test_that("a region that cannot be settled is not called empty", {
  p <- c(1 - 1e-10, 1e-10)
  z <- bvd_region(bvd_margins(p, p), c("agreement", "rho"))
  if (z$status == "unresolved") {
    expect_identical(z$shape, "unknown")
    expect_error(plot(z), "could not be computed")
  } else {
    expect_identical(z$status, "optimal")
    expect_true(z$shape != "empty")
  }
  empty <- bvd_region(winnipeg, c("rho", "agreement"), given = "kappa", at = 0.99)
  expect_identical(c(empty$status, empty$shape), c("infeasible", "empty"))
})
