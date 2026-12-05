# Shared test data. The fixtures in fixtures/ are reference results computed
# once, outside the tests, by code that does not call the package.
fixture <- function(name) readRDS(test_path("fixtures", name))

winnipeg <- matrix(c(38, 5, 0, 1, 33, 11, 3, 0, 10, 14, 5, 6, 3, 7, 3, 10), 4, 4, byrow = TRUE)
new_orleans <- matrix(c(5, 3, 0, 0, 3, 11, 4, 0, 2, 13, 3, 4, 1, 2, 4, 14), 4, 4, byrow = TRUE)

# A table has the margins of m, exactly for counts and to 1e-10 otherwise.
expect_margins <- function(tab, m) {
  if (m$type == "count") {
    expect_identical(as.numeric(rowSums(tab)), as.numeric(m$count_x))
    expect_identical(as.numeric(colSums(tab)), as.numeric(m$count_y))
    expect_true(all(tab == round(tab)))
  } else {
    expect_equal(as.numeric(rowSums(tab)), m$px, tolerance = 1e-10)
    expect_equal(as.numeric(colSums(tab)), m$py, tolerance = 1e-10)
  }
  expect_true(all(tab >= 0))
}

# The coefficient that a whole-number statistic gives, from the definitions,
# for a table of n subjects with margins a and b (scores and positions 1, 2, ...).
coef_from_stat <- function(stat, value, a, b) {
  n <- sum(a); k <- length(a); s <- seq_len(k); p <- a / n; q <- b / n
  switch(stat,
    A = value / n,
    L = { W <- abs(outer(s, s, "-")); 1 - (value / n) / sum(W * outer(p, q)) },
    D = { W <- outer(s, s, "-")^2; 1 - (value / n) / sum(W * outer(p, q)) },
    CP = { sx <- seq_along(a); sy <- seq_along(b); mx <- sum(sx * p); my <- sum(sy * q)
           (value / n - mx * my) / sqrt(sum((sx - mx)^2 * p) * sum((sy - my)^2 * q)) })
}
measure_of <- c(A = "agreement", L = "kappa_linear", D = "kappa_quadratic", CP = "rho")
