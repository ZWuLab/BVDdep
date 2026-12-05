test_that("a table of whole numbers is read as counts and kept", {
  m <- bvd_margins(winnipeg)
  expect_s3_class(m, "bvd_margins")
  expect_identical(m$type, "count")
  expect_identical(m$n, 149)
  expect_identical(m$count_x, c(44, 47, 35, 23))
  expect_identical(m$count_y, c(84, 37, 11, 17))
  expect_identical(m$observed, winnipeg)
  expect_identical(m$scores_x, as.numeric(1:4))
})

test_and_type <- function(x, y = NULL, ...) bvd_margins(x, y, ...)$type

test_that("the rule that tells counts from probabilities follows the cells", {
  expect_identical(test_and_type(winnipeg / sum(winnipeg)), "probability")
  expect_identical(test_and_type(c(0.2, 0.8), c(0.5, 0.5)), "probability")
  expect_identical(test_and_type(c(2, 8), c(5, 5)), "count")
  # fractional cells with whole-number margins are not counts
  expect_error(bvd_margins(matrix(0.5, 2, 2)), "counts or probabilities")
  expect_identical(test_and_type(matrix(0.5, 2, 2), type = "probability"), "probability")
  expect_error(bvd_margins(matrix(0.5, 2, 2), type = "count"), "whole number")
  # a single subject sums to one: a distribution unless stated otherwise
  one <- matrix(c(1, 0, 0, 0), 2)
  expect_identical(test_and_type(one), "probability")
  expect_identical(test_and_type(one, type = "count"), "count")
  # whole-number percentages are read as 100 subjects unless stated otherwise
  pct <- matrix(c(40, 10, 20, 30), 2)
  expect_identical(test_and_type(pct), "count")
  expect_equal(bvd_margins(pct, type = "probability")$px, c(0.6, 0.4))
})

test_that("bad input stops with a message", {
  expect_error(bvd_margins(matrix(c(1, -1, 2, 3), 2)), "negative")
  expect_error(bvd_margins(matrix(c(1, NA, 2, 3), 2)), "missing or infinite")
  expect_error(bvd_margins(matrix(0, 2, 2)), "zero total")
  expect_error(bvd_margins(c(3, 4), c(5, 5)), "counts or probabilities")
  expect_error(bvd_margins(c(3, 4), c(5, 5), type = "count"), "totals")
  expect_error(bvd_margins(c(0.5, 0.5)), "`y` must give")
  expect_error(bvd_margins(winnipeg, c(1, 2)), "not both")
  expect_error(bvd_margins(winnipeg, scores_x = c(1, 2, 2, 3)), "strictly increasing")
  expect_error(bvd_margins(winnipeg, scores_x = 1:3), "one per category")
})

test_that("scores can be attached to a table, which is still kept", {
  m <- bvd_margins(winnipeg, scores_x = c(0, 1, 2, 5), scores_y = c(0, 1, 2, 5))
  expect_identical(m$observed, winnipeg)
  expect_identical(m$scores_y, c(0, 1, 2, 5))
})

test_that("a category with no subjects stays in place", {
  m <- bvd_margins(c(3, 0, 2), c(1, 2, 2))
  expect_identical(m$px, c(0.6, 0, 0.4))
  expect_length(m$scores_x, 3)
})

test_that("printing states the reading", {
  expect_output(print(bvd_margins(winnipeg)), "a table of counts, 149 subjects")
  expect_output(print(bvd_margins(c(0.2, 0.8), c(0.5, 0.5))), "a probability distribution")
})

test_that("regression: margin vectors of counts too large to be added exactly are refused", {
  # (2^53, 1) and (2^53, 0) have different totals, which double precision adds to the same number
  expect_error(bvd_margins(c(2^53, 1), c(2^53, 0)), "too large")
  expect_error(bvd_margins(c(2^53, 1), c(2^53, 0), type = "count"), "too large")
  expect_identical(bvd_margins(c(2^52, 1), c(2^52, 1))$n, 2^52 + 1)
})
