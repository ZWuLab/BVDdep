# ==============================================================================
# File: bvd_attainable.R
# Purpose: For count tables, which values of a coefficient between its two
#   bounds are attained. On count tables the attainable values can have gaps,
#   so the two ends alone do not say what lies between them.
#
# EXPORTED FUNCTIONS:
#   - bvd_attainable()         List the candidate values and mark each
#   - print.bvd_attainable()   Print a summary
#
# INTERNAL HELPERS:
#   - .lattice_step()          Step of the lattice of a whole-number statistic
#   - .gcd()                   Greatest common divisor of whole numbers

#################### EXPORTED MAIN FUNCTIONS ####################

#' Which values of a dependence measure can a contingency table take?
#'
#' A contingency table, that is, a table of counts, cannot always take every
#' value of a dependence measure between the two bounds that [bvd_bounds()]
#' reports. For given margins, some values in between may be impossible. For
#' example, the statement "the raters could have agreed on anywhere from 16 to
#' 53 patients" is right only if every number in between is attained. This
#' function is the one to use after [bvd_bounds()] when more than the two
#' bounds is needed. It lists every candidate value of the measure, that is,
#' every value between the two bounds that corresponds to an integer value of
#' the statistic of the measure. For each candidate value, it says whether some
#' contingency table with the given margins attains it.
#'
#' @inheritParams bvd_bounds
#' @param x A contingency table (a two-way table of counts), or the result of
#'   [bvd_margins()] with margins of counts.
#' @param tol The numerical tolerance of the checks on every table found.
#' @param timeout The time limit in seconds for each integer program. A
#'   search that runs out of time leaves the value `"unresolved"`.
#' @param measure The dependence measure. It must be a measure that an integer
#'   statistic of the table determines. These are the measures of agreement
#'   (`"agreement"`, `"kappa"`, `"kappa_linear"`, `"kappa_quadratic"`, and a
#'   [bvd_kappa()] with integer weights or with weights stated as fractions),
#'   the Pearson correlation `"rho"` when the scores differ by integers,
#'   Spearman's correlation `"spearman"`, and a [bvd_custom()] measure whose
#'   function `g` takes integer values.
#'
#' @return An object of class `bvd_attainable`, a list with
#'   * `values`: a data frame with one row per candidate value, ordered by the
#'     value of the measure. Its columns are `stat`, the integer statistic (for
#'     example, the number of agreeing subjects); `value`, the value of the
#'     measure; `status`, one of `"attained"`, `"not attained"`, and
#'     `"unresolved"`; and `on_lattice`, which is `FALSE` for a value that the
#'     margins alone exclude (see Details);
#'   * `tables`: a list with one contingency table for each attained value, in
#'     the order of the rows of `values`, and `NULL` for the other values;
#'   * `lattice_step`: the step of the lattice of the statistic (see
#'     Details);
#'   * `label`, `stat_label`, `conditions`, `margins`, and `notes`;
#'   * `status`, the status of the two bounds.
#'
#' @details
#' Every measure covered here is a fixed linear function of an integer
#' statistic of the table, such as the number of agreeing subjects. The
#' function first computes the smallest and the largest value of that
#' statistic. Then, for each integer in between, it asks whether a table with
#' the given margins and the side conditions has that value of the statistic.
#' The side conditions are the measures held fixed through `given` and `at`.
#' A value is marked `"attained"` only when such a table has been found and
#' checked. It is marked `"not attained"` only when no such table exists:
#' either the margins alone exclude the value (`on_lattice` is `FALSE`), or
#' the solver has proved that no table has it. Otherwise, for example when the
#' time limit ends a search, the value is `"unresolved"`.
#'
#' **The lattice of the margins.** On tables with fixed margins, the
#' statistic moves in steps. Up to a fixed offset, the statistic is the sum
#' over the cells of an integer weight times the count of the cell, and the
#' matrix of these weights is the kernel of the statistic. Any two tables with
#' the same margins are joined by a sequence of moves. Each move adds one
#' subject to two cells and takes one subject from two other cells, at the
#' corners of a rectangle of occupied rows and columns. A move changes the
#' statistic by the mixed difference of the kernel on that rectangle, that is,
#' the kernel at the two cells that gain a subject minus the kernel at the two
#' cells that lose one. Therefore, the statistic of every table lies on the
#' lattice through one attained value, and the step of this lattice is the
#' greatest common divisor of the mixed differences. For the two weighted
#' kappas, the step is two when every category has subjects.
#'
#' A value off the lattice is marked `on_lattice = FALSE` and
#' `"not attained"` without solving a program. However, a value on the lattice
#' need not be attained. For example, for three subjects in three categories,
#' with one subject in each category, the possible numbers of agreements are 0,
#' 1, and 3. Therefore, each value on the lattice is still decided by a program,
#' in which the side conditions are tested. Note that the lattice itself is
#' computed without the side conditions. With one margin free, a move takes one
#' subject of a row to another column. The step is then the greatest common
#' divisor of the differences of the kernel within each occupied row.
#'
#' **One margin free.** With margins from `bvd_margins(..., free = )`, the
#' listing is offered for agreement and for a [bvd_custom()] measure whose `g`
#' takes integer values and whose constants `affine` do not depend on the
#' margins. The reason is that the statistic of these measures does not depend
#' on the free margin. However, a kappa has no single integer statistic when
#' its chance term varies with the table. For example, two tables with one
#' agreement can have the kappas 0 and -1/2. Therefore, the function stops for
#' a kappa, and [bvd_bounds()] gives its range.
#'
#' The computing time grows with the number of candidate values on the
#' lattice, because the function solves one integer program for each of them.
#'
#' @examples
#' # New Orleans patients of Landis and Koch (1977, Table 1)
#' tab <- ms_diagnosis$new_orleans
#' # Given the margins and the observed correlation, the number of agreeing
#' # patients ranges from 16 to 53, but five values in between are impossible
#' bvd_attainable(tab, "agreement", given = "rho")
#' @export
bvd_attainable <- function(x, measure, given = NULL, at = NULL, tol = 1e-8, timeout = 60) {
  if (.is_tau(measure)) .tau_refuse("attainable")    # not linear in the table (bvd_tau.R)
  m <- .as_margins(x)
  if (m$type != "count") {
    stop("bvd_attainable() is about whole-number tables, so `x` must hold counts. ",
         "For probability distributions every value between the two bounds is attained.")
  }
  # one margin free: the programs of bvd_free.R
  if (.free_side(m) != "none") return(.free_attainable(m, measure, given, at, tol, timeout))
  b <- .bind(measure, m)
  if (is.null(b$S)) {
    stop(sprintf(paste0("\"%s\" has no whole-number statistic on these categories (for the correlation, ",
                        "the scores must be whole numbers), so its candidate values cannot be listed."),
                 b$label))
  }
  conds <- .conditions(m, given, at)
  rc <- .rows_count(conds, m, tol = tol)
  out <- list(label = b$label, stat_label = b$stat_label, notes = rc$notes,
              conditions = .describe_conditions(conds, m, rc$imposed), margins = m)
  class(out) <- "bvd_attainable"
  empty <- data.frame(stat = numeric(0), value = numeric(0), status = character(0),
                      on_lattice = logical(0), stringsAsFactors = FALSE)
  if (rc$infeasible) {
    out$status <- c(lower = "infeasible", upper = "infeasible")
    out$values <- empty; out$tables <- list()
    return(out)
  }
  ends <- .solve_ends(b, m, rc$rows, conds, integer = TRUE, timeout = timeout, tol = tol)
  out$status <- ends$status
  out$notes <- unique(c(out$notes, ends$message))
  if (!all(ends$status == "optimal")) {
    out$values <- empty; out$tables <- list()
    return(out)
  }
  # every whole number of the reduced statistic between its two ends
  cand <- as.numeric(seq(min(ends$t_lower, ends$t_upper), max(ends$t_lower, ends$t_upper)))
  s_row <- matrix(as.vector(b$S), 1L)
  zero <- rep(0, length(b$S))
  exact <- all(vapply(conds, function(cd) !is.null(cd$b$S), logical(1)))
  # The lattice through the attained lower end, on the occupied rows and columns
  step <- .lattice_step(b$S, which(m$count_x > 0), which(m$count_y > 0), "both")
  on <- if (step == 0) cand == ends$t_lower else (cand - ends$t_lower) %% step == 0
  status <- character(length(cand)); tabs <- vector("list", length(cand))
  for (j in seq_along(cand)) {
    if (!on[j]) {                                   # excluded by the margins alone
      status[j] <- "not attained"
      next
    }
    rows <- .bind_rows(rc$rows, list(mat = s_row, dir = "=", rhs = cand[j], tol = 0))
    s <- .bvd_solve("min", zero, m, rows = rows, integer = TRUE, timeout = timeout, tol = tol)
    # a checked table that has what was requested is a witness, whatever the status
    if (!is.null(s$table) && .held_ok(conds, s$table / m$n, if (exact) 1e-9 else 4 * tol, N = s$table)) {
      status[j] <- "attained"
      tabs[[j]] <- .with_names(s$table, m)
    } else if (s$status == "infeasible") {
      status[j] <- "not attained"
    } else {
      status[j] <- "unresolved"
    }
  }
  val <- .value_stat(b, cand, m$n)      # in whole numbers for a kappa (bvd_measures.R)
  ord <- order(val)
  out$values <- data.frame(stat = .stat_shown(b, m, cand)[ord], value = val[ord],
                           status = status[ord], on_lattice = on[ord], stringsAsFactors = FALSE)
  out$tables <- tabs[ord]
  out$lattice_step <- step
  out
}

#' @rdname bvd_attainable
#' @param digits Number of significant digits to print.
#' @param ... Not used.
#' @export
print.bvd_attainable <- function(x, digits = 4, ...) {
  m <- x$margins
  cat("Attainable values of ", x$label, " on tables of counts (", format(m$n), " subjects)\n", sep = "")
  free <- .free_side(m)
  if (free == "none") {
    cat("Held fixed: the row and column totals\n")
  } else {
    cat("Held fixed: the ", if (free == "column") "row" else "column", " totals; the ", free,
        " totals are free\n", sep = "")
  }
  for (cd in x$conditions) cat(strwrap(cd$text, indent = 12, exdent = 14), sep = "\n")
  for (nt in x$notes) cat(strwrap(paste("Note:", nt), exdent = 2), sep = "\n")
  if (all(x$status == "infeasible")) {
    cat("No table of counts has these totals and what else is held fixed.\n")
    return(invisible(x))
  }
  if (!all(x$status == "optimal")) {
    cat("The bounds could not be settled (", paste(x$status, collapse = ", "), "), so no values are listed.\n", sep = "")
    return(invisible(x))
  }
  v <- x$values
  st <- range(v$stat)
  cat(x$stat_label, " from ", format(st[1L]), " to ", format(st[2L]), ": ",
      sum(v$status == "attained"), " of ", nrow(v), " whole numbers are attained\n", sep = "")
  cat(x$label, " from ", .fmt(min(v$value), digits), " to ", .fmt(max(v$value), digits), "\n", sep = "")
  # a listing of version 0.1.0 has no column on_lattice: every value counts as on it
  on <- if (is.null(v$on_lattice)) rep(TRUE, nrow(v)) else v$on_lattice
  if (any(!on)) {
    cat(strwrap(sprintf(paste0("%d of the whole numbers are excluded by the margins alone: the %s moves ",
                               "in steps of %s"), sum(!on), x$stat_label, format(abs(x$lattice_step %||% NA))),
                exdent = 2), sep = "\n")
  }
  gaps <- sort(v$stat[v$status == "not attained" & on])
  if (length(gaps)) {
    cat(strwrap(paste0(if (any(!on)) "not attained, on the lattice: " else "not attained: ",
                       paste(format(gaps), collapse = ", ")), exdent = 2), sep = "\n")
  } else if (all(v$status[on] == "attained")) {
    cat(if (any(!on)) "every whole number on the lattice is attained\n" else
      "every whole number in between is attained\n")
  }
  open <- sort(v$stat[v$status == "unresolved"])
  if (length(open)) {
    cat(strwrap(paste0("unresolved within the time limit: ", paste(format(open), collapse = ", ")),
                exdent = 2), sep = "\n")
  }
  invisible(x)
}

#################### INTERNAL HELPER FUNCTIONS ####################

# The step of the lattice on which the whole-number statistic sum(S * N) lies,
# over the tables of counts with the margins.
#   fixed = "both": both margins fixed. On the occupied rows occ_r and columns
#     occ_c, two tables with the same margins differ by a whole-number
#     combination of moves +1 at (i, j) and (i', j'), -1 at (i, j') and (i', j),
#     and a move changes the statistic by the mixed difference of S on that
#     rectangle. The mixed difference of any rectangle is the sum of those of
#     the adjacent rectangles inside it, so the step is the greatest common
#     divisor of the adjacent mixed differences.
#   fixed = "rows": only the row margin fixed. Two tables with the same rows
#     differ by moves +1 at (i, j), -1 at (i, j'), which change the statistic by
#     S_ij - S_ij', so the step is the gcd of the differences within each
#     occupied row.
# A step of zero means that the statistic is the same on every table. S is a
# whole-number matrix whose entries are below 2^52.
.lattice_step <- function(S, occ_r, occ_c, fixed = c("both", "rows")) {
  fixed <- match.arg(fixed)
  if (fixed == "rows") {
    Sm <- S[occ_r, , drop = FALSE]
    return(.gcd(abs(as.vector(Sm - Sm[, 1L]))))
  }
  if (length(occ_r) < 2L || length(occ_c) < 2L) return(0)
  Sm <- S[occ_r, occ_c, drop = FALSE]
  a <- nrow(Sm); b <- ncol(Sm)
  d <- Sm[-1L, -1L, drop = FALSE] - Sm[-1L, -b, drop = FALSE] -
    Sm[-a, -1L, drop = FALSE] + Sm[-a, -b, drop = FALSE]
  .gcd(abs(as.vector(d)))
}

# Greatest common divisor of nonnegative whole numbers (0 for none or all zero),
# by Euclid's algorithm, exact for numbers below 2^53. A divisor of 1 ends
# the search: the remainder is then zero, and R would warn of a loss of
# accuracy in the modulus of a number above 2^52 by 1, which does not occur.
.gcd <- function(v) {
  g <- 0
  for (a in as.numeric(v)) {
    while (a > 0) {
      if (a == 1) return(1)
      r <- g %% a; g <- a; a <- r
    }
  }
  g
}
