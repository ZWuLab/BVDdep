# ==============================================================================
# File: bvd_frechet.R
# Purpose: The two Frechet tables of a pair of margins, and the check of
#   whether a coefficient's kernel is superadditive, which is the condition
#   under which the Frechet tables attain the coefficient's bounds for every
#   pair of margins (Tchen 1980; Cambanis, Simons and Stout 1976).
#
# EXPORTED FUNCTIONS:
#   - bvd_frechet()          The upper and the lower Frechet table
#   - bvd_superadditive()    Check a coefficient's kernel
#
# INTERNAL HELPERS:
#   - .frechet_upper()       The upper Frechet table, cell by cell
#   - .mixed_expansion()     Mixed differences of a matrix, held exactly
#   - .grow_expansion()      Add a double to an expansion exactly
#   - .expansion_sign(), .expansion_compare(), .expansion_value()
#                            Exact signs and comparisons, and the value shown
#   - .two_sum()             Error-free sum of two doubles

#################### EXPORTED MAIN FUNCTIONS ####################

#' The two Frechet tables of a pair of margins
#'
#' Returns the two extreme tables with the given margins. In the upper
#' Frechet table, the two variables are as concordant as the margins allow.
#' That is, the lowest categories of one variable go with the lowest
#' categories of the other. In the lower Frechet table, the two variables are
#' as discordant as the margins allow.
#'
#' @param x A two-way table (a numeric matrix or a `table`) or the result of
#'   [bvd_margins()].
#'
#' @return A list with the matrices `upper` and `lower`. They hold counts when
#'   the margins are counts, and probabilities otherwise.
#'
#' @details
#' For many dependence measures, these two tables attain the largest and the
#' smallest value that the margins allow. For example, this holds for the
#' Pearson correlation. However, it does not hold for every measure. For
#' Cohen's kappa with three or more categories, the bounds are generally
#' attained by other tables. [bvd_superadditive()] checks a condition on the
#' kernel under which the first case holds for every pair of margins, and
#' [bvd_bounds()] reports the values at the two Frechet tables next to the
#' exact bounds.
#'
#' @references
#' Tchen, A. H. (1980). Inequalities for distributions with given marginals.
#' *The Annals of Probability*, 8(4), 814-827.
#'
#' @examples
#' bvd_frechet(bvd_margins(c(10, 20, 30), c(25, 25, 10)))
#' @export
bvd_frechet <- function(x) {
  m <- .as_margins(x)
  .require_fixed(m, "bvd_frechet()")
  if (m$type == "count") {
    a <- m$count_x; b <- m$count_y
  } else {
    a <- m$px; b <- m$py
  }
  upper <- .frechet_upper(a, b)
  # The lower table is the upper table of the margins with the second
  # variable's categories in reverse order, put back in order.
  k <- length(b)
  lower <- .frechet_upper(a, rev(b))[, rev(seq_len(k)), drop = FALSE]
  # Each margin is checked relative to its own size: in double precision the
  # subtractions above can lose a category far rarer than the others.
  for (tab in list(upper, lower)) {
    dev <- c(abs(rowSums(tab) - a), abs(colSums(tab) - b)); ref <- c(a, b)
    if (any(dev[ref > 0] > 1e-9 * ref[ref > 0]) || any(dev[ref == 0] > 0)) {
      stop("The Frechet tables cannot be computed accurately for these margins: ",
           "a category is too rare next to the others for double-precision arithmetic.")
    }
  }
  list(upper = .with_names(upper, m), lower = .with_names(lower, m))
}

#' Do the two Frechet tables attain the bounds of a measure?
#'
#' For some dependence measures, the two Frechet tables of [bvd_frechet()]
#' attain the smallest and the largest value of the measure, whatever the
#' margins. This function checks the condition, called superadditivity, under
#' which this is guaranteed.
#'
#' @param measure The measure: a short name such as `"kappa_linear"`, or an
#'   object from [bvd_kappa()], [bvd_rho()], [bvd_agreement()], or
#'   [bvd_custom()].
#' @param x A two-way table, the result of [bvd_margins()], or a single
#'   integer. The integer is the number of categories, for a measure whose
#'   kernel depends only on that number, such as weighted kappa.
#' @param tol The tolerance of the signs. A difference of at least `-tol`
#'   counts as nonnegative, and a difference of at most `tol` counts as
#'   nonpositive. Each difference of the entries as stored is compared with
#'   `-tol` and `tol` exactly. Therefore, with `tol = 0`, the answer is
#'   decided by the exact signs. With a positive `tol`, a kernel with slightly
#'   negative differences can be called superadditive, and the statement on
#'   the Frechet tables then holds only approximately.
#'
#' @return A list with
#'   * `superadditive`: `TRUE` when every adjacent mixed difference of the
#'     kernel is nonnegative (at least `-tol`). With `tol = 0`, the upper
#'     Frechet table then attains the largest value of the measure and the
#'     lower Frechet table attains the smallest, for every pair of margins.
#'     The condition is sufficient, not necessary: for particular margins,
#'     the Frechet tables can attain the bounds of a measure that is neither
#'     superadditive nor subadditive.
#'   * `subadditive`: `TRUE` when every difference is nonpositive. Then the
#'     roles of the two Frechet tables are exchanged.
#'   * `min_difference` and `max_difference`: the smallest and the largest of
#'     the differences defined under Details.
#'   * `where_min` and `where_max`: the \eqn{(i, j)} at which each of these
#'     two differences occurs.
#'
#' @details
#' Once the margins are given, the measure is linear in the joint
#' distribution. Write it as \eqn{\alpha + \beta \sum_{ij} g_{ij} P_{ij}}.
#' The function looks at the kernel \eqn{k_{ij} = \beta g_{ij}} and computes
#' its adjacent mixed differences
#' \deqn{k_{i+1,j+1} - k_{i+1,j} - k_{i,j+1} + k_{ij}.}
#' If all of them are nonnegative, the kernel is superadditive. Then the
#' Frechet tables attain the bounds for every pair of margins, when no other
#' measure is held fixed (Tchen 1980; Cambanis, Simons and Stout 1976).
#'
#' A `FALSE` answer says only that this guarantee is missing. For a
#' particular pair of margins, the Frechet tables may still attain the
#' bounds, and [bvd_bounds()] reports whether they do.
#'
#' A table with a single row or a single column has no mixed difference. The
#' function then returns `TRUE` for both properties.
#'
#' Each mixed difference is the sum of four entries with signs. The function
#' holds it exactly, as an error-free sum of the four terms in double
#' precision. The two answers compare these exact sums with `-tol` and `tol`.
#' Therefore, entries of very different sizes do not hide a nonzero
#' difference. The reported differences are rounded to doubles only for
#' display. Each of them is within about one unit in the last place of the
#' exact difference and has its exact sign. If an entry, or the slope
#' \eqn{\beta} of the measure times an entry, is too large for double
#' precision, the function warns and returns `NA`.
#'
#' @references
#' Cambanis, S., Simons, G. and Stout, W. (1976). Inequalities for
#' \eqn{E k(X, Y)} when the marginals are fixed. *Zeitschrift fuer
#' Wahrscheinlichkeitstheorie und verwandte Gebiete*, 36(4), 285-294.
#'
#' Tchen, A. H. (1980). Inequalities for distributions with given marginals.
#' *The Annals of Probability*, 8(4), 814-827.
#'
#' @examples
#' bvd_superadditive("kappa", 4)            # not superadditive
#' bvd_superadditive("kappa_quadratic", 4)  # superadditive
#' bvd_superadditive("kappa", 2)            # superadditive on two categories
#' @export
bvd_superadditive <- function(measure, x, tol = 1e-12) {
  if (is.numeric(x) && length(x) == 1L && !is.matrix(x)) {
    if (!is.finite(x) || x != round(x) || x < 1) stop("The number of categories must be a positive whole number.")
    m <- bvd_margins(rep(1 / x, x), rep(1 / x, x))
  } else {
    m <- .as_margins(x)
    .require_fixed(m, "bvd_superadditive()")
  }
  b <- .bind(measure, m, range_check = FALSE)       # the kernel is read as given, never summed
  # the kernel as given (a custom kernel before its internal shift)
  K <- b$B * (if (!is.null(b$G_raw)) b$G_raw else b$G)
  r <- nrow(K); k <- ncol(K)
  if (r < 2L || k < 2L) {
    return(list(superadditive = TRUE, subadditive = TRUE, min_difference = NA_real_,
                max_difference = NA_real_, where_min = NULL, where_max = NULL))
  }
  # The adjacent mixed differences of the entries of K as stored, each held
  # exactly as an expansion (an error-free sum of its four terms). The user's
  # `tol` is compared with the exact differences: d >= -tol is the sign of the
  # exact sum d + tol, and d <= tol that of d - tol. Only then is each
  # difference rounded to a double for display.
  E <- .mixed_expansion(K)
  above <- if (is.null(E)) NULL else .expansion_compare(E, tol)     # sign of d + tol
  below <- if (is.null(E)) NULL else .expansion_compare(E, -tol)    # sign of d - tol
  if (is.null(E) || is.null(above) || is.null(below)) {
    warning("The kernel's entries are too large for its mixed differences to be computed in double precision.")
    return(list(superadditive = NA, subadditive = NA, min_difference = NA_real_,
                max_difference = NA_real_, where_min = NULL, where_max = NULL))
  }
  D <- .expansion_value(E, r - 1L, k - 1L)
  wmin <- arrayInd(which.min(D), dim(D)); wmax <- arrayInd(which.max(D), dim(D))
  list(superadditive = all(above >= 0), subadditive = all(below <= 0),
       min_difference = min(D), max_difference = max(D),
       where_min = c(i = wmin[1L], j = wmin[2L]), where_max = c(i = wmax[1L], j = wmax[2L]))
}

#################### INTERNAL HELPER FUNCTIONS ####################

# The adjacent mixed differences K[i+1, j+1] - K[i+1, j] - K[i, j+1] + K[i, j]
# of the entries as stored, each held exactly. Each is the sum of four
# doubles, held as an expansion: Shewchuk's grow-expansion (.grow_expansion())
# adds one term at a time with error-free sums, and the components it returns
# are nonoverlapping, in increasing magnitude, and sum exactly to the
# difference. Returns the list of components, each an (r - 1) by (k - 1)
# matrix, or NULL when a sum overflows.
.mixed_expansion <- function(K) {
  r <- nrow(K); k <- ncol(K)
  terms <- list(K[-1L, -1L, drop = FALSE], -K[-1L, -k, drop = FALSE],
                -K[-r, -1L, drop = FALSE], K[-r, -k, drop = FALSE])
  e <- list(terms[[1L]])
  for (q in terms[-1L]) e <- .grow_expansion(e, q)
  if (any(!is.finite(unlist(e)))) return(NULL)
  e
}

# Add the double q (elementwise) to the expansion e exactly: the components
# of the result sum exactly to sum(e) + q (Shewchuk's grow-expansion).
.grow_expansion <- function(e, q) {
  grown <- vector("list", length(e) + 1L)
  for (i in seq_along(e)) {
    z <- .two_sum(q, e[[i]])
    grown[[i]] <- z$err; q <- z$sum
  }
  grown[[length(e) + 1L]] <- q
  grown
}

# The exact sign of each expansion: the sign of its most significant nonzero
# component (the components are nonoverlapping).
.expansion_sign <- function(e) {
  sgn <- sign(e[[length(e)]])
  for (i in rev(seq_len(length(e) - 1L))) sgn <- ifelse(sgn == 0, sign(e[[i]]), sgn)
  sgn
}

# The exact sign of d + t for each expansion d and a number t (t may be
# infinite). NULL when the sum overflows.
.expansion_compare <- function(e, t) {
  if (is.infinite(t)) return(array(sign(t), dim(e[[1L]])))
  g <- .grow_expansion(e, array(t, dim(e[[1L]])))
  if (any(!is.finite(unlist(g)))) return(NULL)
  .expansion_sign(g)
}

# Each expansion rounded to a double for display: the components summed from
# the smallest up, which gives a double within about one unit in the last
# place of the exact value, with the exact sign enforced (a nonzero value that
# rounds to zero is shown as the smallest normal double with its sign).
.expansion_value <- function(e, nr, nc) {
  sgn <- .expansion_sign(e)
  v <- Reduce(`+`, e)
  v <- ifelse(sign(v) == sgn, v, sgn * .Machine$double.xmin)
  matrix(v, nr, nc)
}

# The error-free sum of two doubles (Knuth): sum + err equals a + b exactly,
# with sum the rounded sum. Elementwise.
.two_sum <- function(a, b) {
  s <- a + b
  bb <- s - a
  list(sum = s, err = (a - (s - bb)) + (b - bb))
}

# Upper Frechet table of the margins a and b (same total), cell by cell:
# fill the current cell with the smaller of what its row and its column still
# need, then move on from whichever is used up. With whole-number margins
# every cell is a whole number.
.frechet_upper <- function(a, b) {
  r <- length(a); k <- length(b)
  tab <- matrix(0, r, k)
  i <- 1L; j <- 1L
  while (i <= r && j <= k) {
    if (a[i] <= b[j]) {
      tab[i, j] <- a[i]; b[j] <- b[j] - a[i]; a[i] <- 0
      i <- i + 1L
    } else {
      tab[i, j] <- b[j]; a[i] <- a[i] - b[j]; b[j] <- 0
      j <- j + 1L
    }
  }
  tab
}
