# ==============================================================================
# File: bvd_table.R
# Purpose: Construct a table with given margins and specified values of one or
#   more coefficients, and draw samples from a table.
#
# EXPORTED FUNCTIONS:
#   - bvd_table()         A distribution or a count table that meets the targets
#   - print.bvd_table()   Print it
#   - bvd_sample()        Draw pairs from a joint table

#################### EXPORTED MAIN FUNCTIONS ####################

#' Construct a table with chosen values of dependence measures
#'
#' The design of a simulation of two discrete variables needs a joint
#' distribution with chosen margins and chosen values of some dependence
#' measures, for example a kappa and a correlation. This design is the main
#' use of `bvd_table()`. It constructs a two-way table that has the given
#' margins and the chosen values, or it reports that no such table exists or
#' that it could not settle the question.
#' The chosen values are called the targets. Then [bvd_sample()] draws data
#' from the joint distribution.
#'
#' @inheritParams bvd_bounds
#' @param x A two-way table (a numeric matrix or a `table`) or the result of
#'   [bvd_margins()]. Only its margins are used.
#' @param tol The numerical tolerance of the checks on the table returned. A
#'   target is met within the tolerances that [bvd_bounds()] describes for a
#'   held measure.
#' @param timeout The time limit in seconds for the integer program of a
#'   contingency table. A search that runs out of time is reported as
#'   `"unresolved"`.
#' @param measures A measure, or a list of measures, whose values are chosen.
#' @param values The values that the measures must take, that is, the
#'   targets. Each measure has one entry. The entry is a single number for an
#'   exact value, `c(lower, upper)` for an interval, or a value as printed in
#'   a report, made by [bvd_printed()]. With several measures, `values` is a
#'   list, or a numeric vector with one number for each measure.
#' @param tables Which kind of table to construct. `"auto"` (the default)
#'   returns a contingency table, that is, a table of counts, when the margins
#'   are counts. Otherwise, it returns a probability distribution.
#'
#' @return An object of class `bvd_table`, a list with
#'   * `status`: `"optimal"` when a table was found, `"infeasible"` when none
#'     exists, and `"unresolved"` when the package could not settle the
#'     question;
#'   * `table`: the table, in probabilities or in counts. It is `NULL` unless
#'     `status` is `"optimal"`;
#'   * `values`: the values of the measures in that table. For a contingency
#'     table, they are computed from its counts;
#'   * `independence_weight`: for a probability distribution, the weight
#'     explained under "Which distribution is returned";
#'   * `type`, `targets`, `notes` and `margins`.
#'
#' @section Which distribution is returned:
#' Usually many distributions meet the targets, so the function needs a rule
#' to choose one. It returns a distribution that is as close to independence
#' as the targets allow, in the following sense. The distribution contains
#' the largest possible multiple \eqn{\lambda} of the independence table
#' \eqn{p_i q_j}, that is, of the table in which every cell is the product of
#' its row and column proportions. The number \eqn{\lambda} is returned as
#' `independence_weight`.
#'
#' Two things follow. First, every cell is at least \eqn{\lambda p_i q_j}.
#' Therefore, when \eqn{\lambda > 0}, no cell is empty unless its row or its
#' column has a zero total, which is what simulated data should usually look
#' like. When the targets lie on the boundary of what the margins allow,
#' \eqn{\lambda} is usually zero, and some cells can be empty.
#'
#' Second, there is a simple way to think of drawing from the distribution.
#' With probability \eqn{\lambda}, the two variables are drawn independently.
#' Otherwise, the pair is drawn from a second, more extreme table with the
#' same margins. This is a description of how to sample. It does not mean
#' that a fraction \eqn{\lambda} of real subjects behaves independently.
#'
#' The weight \eqn{\lambda} is unique. However, the distribution need not be
#' unique. Several distributions can share the largest weight, and the
#' function returns one of them.
#'
#' @section Contingency tables:
#' For margins of counts, the function returns one contingency table that
#' meets the targets, if there is one. It is generally one of many. A target
#' for a measure without an integer statistic is met within `tol`, as
#' [bvd_bounds()] describes for a held measure. Note that
#' a contingency table can take only certain values of a measure. Therefore,
#' a target for a contingency table is best given as an interval, not as a
#' rounded number (see [bvd_bounds()]).
#'
#' @examples
#' # A distribution on four categories with kappa 0.4 and correlation 0.6
#' m <- bvd_margins(c(0.30, 0.32, 0.23, 0.15), c(0.56, 0.25, 0.07, 0.12))
#' tb <- bvd_table(m, list("kappa", "rho"), c(0.4, 0.6))
#' tb
#' set.seed(1)
#' head(bvd_sample(200, tb))
#'
#' # A target that the margins do not allow: the status is "infeasible"
#' bvd_table(m, "kappa", 0.9)$status
#' @export
bvd_table <- function(x, measures, values, tables = c("auto", "probability", "count"),
                      tol = 1e-8, timeout = 60) {
  tables <- match.arg(tables)
  m <- .as_margins(x)
  .require_fixed(m, "bvd_table()")
  if (missing(values) || is.null(values)) stop("Give the values of the coefficients in `values`.")
  if (.any_tau(measures)) .tau_refuse("table")       # not linear in the table (bvd_tau.R)
  if (tables == "count" && m$type != "count") {
    stop("`tables = \"count\"` needs margins of counts, but `x` holds probabilities.")
  }
  type <- if (tables == "auto") m$type else tables
  conds <- .conditions(m, measures, values)
  out <- list(status = "unresolved", table = NULL, values = NULL, independence_weight = NULL,
              type = type, targets = .describe_conditions(conds, m), notes = character(0),
              margins = m)
  class(out) <- "bvd_table"
  r <- length(m$px); k <- length(m$py); nc <- r * k
  if (type == "count") {
    rc <- .rows_count(conds, m, tol = tol)
    out$notes <- rc$notes
    out$targets <- .describe_conditions(conds, m, rc$imposed)
    if (rc$infeasible) {
      out$status <- "infeasible"
      return(out)
    }
    s <- .bvd_solve("min", rep(0, nc), m, rows = rc$rows, integer = TRUE, timeout = timeout, tol = tol)
    tab <- s$table
  } else {
    # Largest independent weight: maximize lambda subject to
    #   X in the transportation polytope (mass units), the targets on X,
    #   X_ij - lambda * tot * p_i q_j >= 0,  0 <= lambda <= 1.
    # Each floor row is divided by its independence cell, so that a rare cell
    # weighs as much as a common one: X_ij / (tot * p_i q_j) - lambda >= 0.
    tot <- .mass(m)
    pind <- as.vector(outer(m$px, m$py))
    live <- which(pind > 0)                    # the other cells are empty in every table
    fmat <- matrix(0, length(live), nc + 1L)
    fmat[cbind(seq_along(live), live)] <- 1 / (tot * pind[live])
    fmat[, nc + 1L] <- -1
    floor_rows <- list(mat = fmat, dir = rep(">=", length(live)), rhs = rep(0, length(live)),
                       tol = rep(1e-7, length(live)), raw = rep(TRUE, length(live)))
    rows <- .bind_rows(.rows_probability(conds, m, aux = 1L, tol = tol), floor_rows)
    s <- .bvd_solve("max", c(rep(0, nc), 1), m, rows = rows, integer = FALSE, aux = 1L,
                    aux_upper = 1, timeout = Inf, tol = tol)
    tab <- if (!is.null(s$table)) s$table / tot else NULL
    if (!is.null(tab) && s$status == "optimal") {
      # The weight the solver reports must be the weight the table has:
      # the smallest ratio of a cell to its independence cell.
      has <- min(1, min(as.vector(tab)[live] / pind[live]))
      if (abs(has - s$aux[1L]) > 1e-6) {
        s$status <- "unresolved"
        s$message <- "the independence weight of the table found differs from the solver's value"
      } else {
        out$independence_weight <- has
      }
    }
  }
  if (s$status == "infeasible") {
    out$status <- "infeasible"
    return(out)
  }
  # For a count table any checked table answers the question, proved optimal
  # or not: the program has no objective.
  if (is.null(tab) || (type == "probability" && s$status != "optimal")) {
    out$notes <- c(out$notes, s$message)
    return(out)
  }
  P <- tab / sum(tab)
  exact <- type == "count" && all(vapply(conds, function(cd) !is.null(cd$b$S), logical(1)))
  N <- if (type == "count") tab else NULL      # a count table: the values from the counts
  if (!.held_ok(conds, P, if (exact) 1e-9 else 4 * tol, N = N)) {
    out$notes <- c(out$notes, "the table found does not have the values requested")
    return(out)
  }
  out$status <- "optimal"
  out$table <- .with_names(tab, m)
  out$values <- .held_values(conds, P, N = N)
  out
}

#' @rdname bvd_table
#' @param digits Number of significant digits to print.
#' @param ... Not used.
#' @export
print.bvd_table <- function(x, digits = 4, ...) {
  m <- x$margins
  what <- if (x$type == "count") sprintf("table of counts (%s subjects)", format(m$n)) else "probability distribution"
  cat("A ", what, " with the given row and column totals and\n", sep = "")
  for (cd in x$targets) cat(strwrap(cd$text, indent = 4, exdent = 6), sep = "\n")
  for (nt in x$notes) cat(strwrap(paste("Note:", nt), exdent = 2), sep = "\n")
  if (x$status == "infeasible") {
    cat("None exists: the row and column totals do not allow these values.\n")
    return(invisible(x))
  }
  if (x$status != "optimal") {
    cat("The solver could not settle whether one exists.\n")
    return(invisible(x))
  }
  if (x$type == "count") print(x$table) else print(round(x$table, digits))
  cat("values attained: ", paste(sprintf("%s = %s", names(x$values), .fmt(x$values, digits)),
                                 collapse = ", "), "\n", sep = "")
  if (!is.null(x$independence_weight)) {
    cat(strwrap(sprintf(paste0("independence weight: %s (the share of the independence table in this ",
                               "distribution, the largest possible; other distributions may share it)"),
                        .fmt(x$independence_weight, digits)), exdent = 4), sep = "\n")
  } else {
    cat("one of possibly several such tables\n")
  }
  invisible(x)
}

#' Draw pairs from a joint distribution
#'
#' Simulated data for two discrete variables are pairs of categories drawn
#' from a joint distribution, for example a distribution constructed by
#' [bvd_table()]. This function draws `n` independent pairs of categories
#' from a joint distribution given as a two-way table.
#'
#' @param n The number of pairs to draw.
#' @param table A two-way table of probabilities or counts, or the result of
#'   [bvd_table()]. The table is divided by its total.
#' @param scores_x,scores_y The values to report for the categories of the
#'   first and of the second variable. For a [bvd_table()] result, they
#'   default to the scores of its margins. Otherwise, they default to
#'   `1, 2, ...`.
#' @param as `"pairs"` (the default) returns a data frame with one row per
#'   pair and the columns `x` and `y`. `"table"` returns the contingency table
#'   of the sample, that is, its table of counts.
#'
#' @return A data frame of `n` rows, or an integer matrix of counts.
#'
#' @details
#' A sample does not reproduce the distribution it comes from exactly. Its
#' margins and its dependence measures vary from sample to sample around
#' those of `table`. To get a contingency table of `n` subjects with exactly
#' the chosen margins, and with the chosen values of the measures as closely
#' as [bvd_table()] imposes them, use [bvd_table()] on margins of counts
#' instead.
#'
#' The draw uses the random number generator of R. Therefore, call
#' [set.seed()] first for a reproducible sample.
#'
#' @examples
#' P <- matrix(c(0.30, 0.10,
#'               0.05, 0.55), 2, 2, byrow = TRUE)
#' set.seed(1)
#' bvd_sample(100, P, as = "table")
#' head(bvd_sample(100, P, scores_x = c(0, 1), scores_y = c(0, 1)))
#' @export
bvd_sample <- function(n, table, scores_x = NULL, scores_y = NULL, as = c("pairs", "table")) {
  as <- match.arg(as)
  if (inherits(table, "bvd_table")) {
    if (is.null(table$table)) stop("This bvd_table() result holds no table (status: ", table$status, ").")
    # the scores of the margins the table was built for
    if (is.null(scores_x)) scores_x <- table$margins$scores_x
    if (is.null(scores_y)) scores_y <- table$margins$scores_y
    table <- table$table
  }
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 0 || n != round(n)) {
    stop("`n` must be a single whole number.")
  }
  if (length(dim(table)) != 2L) stop("`table` must be a two-way numeric table.")
  P <- unclass(as.matrix(table))
  if (!is.numeric(P)) stop("`table` must be a two-way numeric table.")
  .check_numbers(P, "The table")
  if (sum(P) <= 0) stop("The table has a zero total.")
  r <- nrow(P); k <- ncol(P)
  scores_x <- .check_scores(scores_x, r, "scores_x")
  scores_y <- .check_scores(scores_y, k, "scores_y")
  counts <- matrix(stats::rmultinom(1L, n, as.vector(P) / sum(P)), r, k)
  if (as == "table") {
    dimnames(counts) <- dimnames(table)
    return(counts)
  }
  cell <- rep(seq_len(r * k), as.vector(counts))
  if (length(cell) > 1L) cell <- cell[sample.int(length(cell))]     # random order of the subjects
  data.frame(x = scores_x[(cell - 1L) %% r + 1L], y = scores_y[(cell - 1L) %/% r + 1L])
}
