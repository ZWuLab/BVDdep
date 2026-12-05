# ==============================================================================
# File: bvd_margins.R
# Purpose: The margins object. It reads a two-way table or two margin vectors,
#   decides whether they are counts or probabilities, attaches the scores and
#   the category names, and keeps the observed table when there is one.
#
# EXPORTED FUNCTIONS:
#   - bvd_margins()        Build the margins object
#   - print.bvd_margins()  Print it
#
# INTERNAL HELPERS:
#   - .as_margins()        Coerce a table or a margins object
#   - .is_whole()          Whole-number test
#   - .check_scores()      Validate one score vector
#   - .with_names()        Put the category names on a table
#   - .type_text()         One-line statement of how the input was read
#   - .one_margin()        The margins object with one margin free
#   - .free_side()         Which margin is free ("none" for a 0.1.0 object)
#   - .require_fixed()     Stop when a function needs both margins

#################### EXPORTED MAIN FUNCTIONS ####################

#' Margins of a two-way table
#'
#' The margins of a two-way table are its row totals and its column totals.
#' For two raters, they say how often each rater used each category. This
#' function reads a two-way table, or the two margins alone, and records how
#' the other functions of the package should treat it. Most users never call
#' it, because every function that takes `x` accepts a table directly. It is
#' needed for three purposes: to give the two margins without a table, to
#' attach scores to the categories, and to say explicitly whether the numbers
#' are counts or probabilities.
#'
#' @param x A two-way table (a numeric matrix or a `table`), with the first
#'   variable in the rows and the second in the columns. Alternatively, a
#'   numeric vector that holds the margin of the first variable.
#' @param y The margin of the second variable, when `x` is a vector. Leave it
#'   `NULL` when `x` is a table.
#' @param scores_x,scores_y Numeric scores of the categories of the first and
#'   of the second variable, in strictly increasing order. They default to
#'   `1, 2, ...`. The scores are used by the Pearson correlation and by
#'   user-defined measures. The measures of agreement match the categories by
#'   their position and ignore the scores.
#' @param type How to read the numbers. With `"auto"` (the default), a table
#'   whose cells are all integers and whose total exceeds one is a table of
#'   counts, and a table that sums to one, to within \eqn{10^{-8}}, is a
#'   probability distribution.
#'   Anything else is an error. The values `"count"` and `"probability"` set
#'   the reading explicitly. With `"probability"`, the table is divided by its
#'   total.
#' @param free Which margin is not known. With `"none"` (the default), both
#'   margins are given. With `"column"`, only the margin of the first variable
#'   is known. It is given as the vector `x`, with `y = NULL`. With `"row"`,
#'   only the margin of the second variable is known. It is given as the
#'   vector `y`, with `x = NULL`. In both cases the table is square, with the
#'   categories of the known margin, and the other margin is whatever the
#'   table gives. [bvd_bounds()] and [bvd_attainable()] accept such margins.
#'   The other functions stop with a message.
#'
#' @return An object of class `bvd_margins`, a list with the following
#'   elements: the two margins as probabilities (`px`, `py`); the `type`
#'   (`"count"` or `"probability"`); for a contingency table, the number of
#'   subjects `n` and the margins as counts (`count_x`, `count_y`); the
#'   scores; the category names; the `observed` table when `x` was a table;
#'   and `free`. With a free margin, the elements of that margin (`py` and
#'   `count_y`, or `px` and `count_x`) are `NULL`.
#'
#' @details
#' Counts and probabilities answer different questions. With counts, the
#' package also reports results for contingency tables, that is, tables of
#' counts of the same `n` subjects. These results say what a study of `n`
#' subjects could have produced. With probabilities, the package reports
#' results for probability distributions only.
#'
#' A table of integer percentages that sum to 100 looks like a table of 100
#' subjects, and it is read as one. Give `type = "probability"` if that is not
#' what is meant. Similarly, a table of a single subject sums to one, and it is
#' read as a probability distribution unless `type = "count"` is given.
#'
#' A category with a zero total is allowed, and it stays in its place.
#'
#' @examples
#' # A table of two raters and four categories (counts of patients)
#' tab <- ms_diagnosis$winnipeg
#' bvd_margins(tab)
#'
#' # The two margins alone, as probabilities
#' bvd_margins(c(0.2, 0.5, 0.3), c(0.3, 0.4, 0.3))
#'
#' # Scores other than 1, 2, 3
#' bvd_margins(c(0.2, 0.5, 0.3), c(0.3, 0.4, 0.3),
#'             scores_x = c(0, 1, 5), scores_y = c(0, 1, 5))
#'
#' # Only the first rater's counts are known
#' bvd_margins(c(44, 47, 35, 23), free = "column")
#' @export
bvd_margins <- function(x, y = NULL, scores_x = NULL, scores_y = NULL,
                        type = c("auto", "probability", "count"),
                        free = c("none", "column", "row")) {
  type <- match.arg(type)
  free <- match.arg(free)
  if (free != "none") return(.one_margin(if (missing(x)) NULL else x, y, scores_x, scores_y, type, free))
  observed <- NULL
  if (inherits(x, "bvd_margins")) {
    stop("`x` is already a margins object. Pass the table or the two margin vectors.")
  }
  if (is.matrix(x) || inherits(x, "table") || is.data.frame(x)) {
    # ---- a table: its cells decide the reading, and the table is kept --------
    if (!is.null(y)) stop("Give either a table `x`, or two margin vectors `x` and `y`, not both.")
    if (length(dim(x)) != 2L) stop("`x` must be a two-way table; this one has ", length(dim(x)), " dimensions.")
    names_dim <- dimnames(x)
    tab <- unclass(as.matrix(x))
    storage.mode(tab) <- "double"
    dimnames(tab) <- NULL
    .check_numbers(tab, "The table")
    if (max(tab) <= 0) stop("The table has a zero total.")
    total <- sum(tab)
    if (!is.finite(total)) {                       # entries so large that their sum overflows
      if (type == "count") stop("The counts are too large to be added exactly.")
      tab <- tab / max(tab); total <- sum(tab)
    }
    whole <- all(.is_whole(tab))
    type <- .decide_type(type, whole, total, "table")
    if (type == "count") {
      if (total >= 2^53) stop("The counts are too large to be added exactly.")
      count_x <- rowSums(tab); count_y <- colSums(tab); n <- total
      px <- count_x / n; py <- count_y / n
    } else {
      tab <- tab / total
      count_x <- count_y <- NULL; n <- NA_real_
      px <- rowSums(tab); py <- colSums(tab)
    }
    observed <- tab
    names_x <- names_dim[[1L]]; names_y <- names_dim[[2L]]
  } else {
    # ---- two margin vectors ------------------------------------------------
    if (is.null(y)) stop("`x` is a vector, so `y` must give the margin of the second variable.")
    if (!is.numeric(x) || !is.numeric(y)) stop("The two margins must be numeric vectors.")
    names_x <- names(x); names_y <- names(y)
    x <- as.numeric(x); y <- as.numeric(y)
    .check_numbers(x, "The margin `x`"); .check_numbers(y, "The margin `y`")
    if (sum(x) <= 0 || sum(y) <= 0) stop("A margin has a zero total.")
    whole <- all(.is_whole(x)) && all(.is_whole(y))
    same_total <- abs(sum(x) - sum(y)) <= 1e-8 * max(sum(x), sum(y))
    type <- .decide_type(type, whole && same_total, sum(x), "margins",
                         both_one = abs(sum(x) - 1) <= 1e-8 && abs(sum(y) - 1) <= 1e-8)
    if (type == "count") {
      if (!whole) stop("With `type = \"count\"` the margins must be whole numbers.")
      # as for a table: a total of 2^53 or more cannot be added exactly, so two
      # different totals could compare equal
      if (sum(x) >= 2^53 || sum(y) >= 2^53) stop("The counts are too large to be added exactly.")
      if (sum(x) != sum(y)) {
        stop(sprintf("The two margins of counts have different totals (%s and %s).",
                     format(sum(x)), format(sum(y))))
      }
      count_x <- x; count_y <- y; n <- sum(x)
      px <- x / n; py <- y / n
    } else {
      count_x <- count_y <- NULL; n <- NA_real_
      px <- .normalize(x); py <- .normalize(y)
    }
  }
  r <- length(px); k <- length(py)
  scores_x <- .check_scores(scores_x, r, "scores_x")
  scores_y <- .check_scores(scores_y, k, "scores_y")
  structure(list(px = px, py = py, type = type, n = n,
                 count_x = count_x, count_y = count_y,
                 scores_x = scores_x, scores_y = scores_y,
                 names_x = names_x, names_y = names_y,
                 observed = observed, free = "none"),
            class = "bvd_margins")
}

#' @rdname bvd_margins
#' @param ... Not used.
#' @export
print.bvd_margins <- function(x, ...) {
  free <- .free_side(x)
  if (free != "none") {
    known <- if (free == "column") "first variable (rows)" else "second variable (columns)"
    v <- if (free == "column") (if (x$type == "count") x$count_x else x$px) else
      (if (x$type == "count") x$count_y else x$py)
    cat("One margin of a ", length(v), " by ", length(v), " table: ", .type_text(x), "\n", sep = "")
    cat("  ", known, ": ", paste(if (x$type == "count") format(v) else format(v, digits = 4), collapse = ", "),
        "\n", sep = "")
    cat("  the margin of the ", if (free == "column") "second variable (columns)" else "first variable (rows)",
        " is free\n", sep = "")
    return(invisible(x))
  }
  cat("Margins (row and column totals) of a ", length(x$px), " by ", length(x$py), " table: ",
      .type_text(x), "\n", sep = "")
  if (x$type == "count") {
    cat("  first variable (rows):     ", paste(format(x$count_x), collapse = ", "), "\n", sep = "")
    cat("  second variable (columns): ", paste(format(x$count_y), collapse = ", "), "\n", sep = "")
  } else {
    cat("  first variable (rows):     ", paste(format(x$px, digits = 4), collapse = ", "), "\n", sep = "")
    cat("  second variable (columns): ", paste(format(x$py, digits = 4), collapse = ", "), "\n", sep = "")
  }
  cat("  scores: ", paste(format(x$scores_x), collapse = ", "), " (rows); ",
      paste(format(x$scores_y), collapse = ", "), " (columns)\n", sep = "")
  if (!is.null(x$observed)) cat("  the observed table is kept\n")
  invisible(x)
}

#################### INTERNAL HELPER FUNCTIONS ####################

# The margins object when one margin is free (bvd_margins(free = ...)). The
# known margin is a vector; the table is square, with its categories, so the
# free side takes the same names and default scores. The rule for counts and
# probabilities is that of a table, applied to the one vector.
.one_margin <- function(x, y, scores_x, scores_y, type, free) {
  known <- if (free == "column") x else y
  other <- if (free == "column") y else x
  if (is.matrix(x) || inherits(x, "table") || is.data.frame(x) ||
      is.matrix(y) || inherits(y, "table") || is.data.frame(y)) {
    stop("A full table and `free` cannot be combined: with a table both margins are known.")
  }
  if (!is.null(other)) {
    stop(if (free == "column") {
      "With `free = \"column\"` give the known margin as `x` and leave `y` NULL; two margins and `free` cannot be combined."
    } else {
      "With `free = \"row\"` give the known margin as `y` and leave `x` NULL; two margins and `free` cannot be combined."
    })
  }
  if (is.null(known) || !is.numeric(known)) {
    stop(sprintf("With `free = \"%s\"` the known margin `%s` must be a numeric vector.", free,
                 if (free == "column") "x" else "y"))
  }
  nm <- names(known)
  v <- as.numeric(known)
  .check_numbers(v, "The known margin")
  total <- sum(v)
  if (total <= 0) stop("The known margin has a zero total.")
  whole <- all(.is_whole(v))
  if (type == "count" && !whole) stop("With `type = \"count\"` the known margin must hold whole numbers.")
  if (type == "auto") {
    type <- if (abs(total - 1) <= 1e-8) "probability" else if (whole && total > 1) "count" else {
      stop("Cannot tell whether the known margin holds counts or probabilities: its entries are not ",
           "all whole numbers and do not sum to one. Give `type = \"count\"` or `type = \"probability\"`.")
    }
  }
  k <- length(v)
  if (type == "count") {
    if (total >= 2^53) stop("The counts are too large to be added exactly.")
    counts <- v; n <- total; p <- v / n
  } else {
    counts <- NULL; n <- NA_real_
    p <- .normalize(v)
  }
  out <- list(px = NULL, py = NULL, type = type, n = n, count_x = NULL, count_y = NULL,
              scores_x = .check_scores(scores_x, k, "scores_x"),
              scores_y = .check_scores(scores_y, k, "scores_y"),
              names_x = nm, names_y = nm, observed = NULL, free = free)
  if (free == "column") { out$px <- p; out$count_x <- counts } else { out$py <- p; out$count_y <- counts }
  structure(out, class = "bvd_margins")
}

# Which margin is free: "none", "column" or "row". An object of version 0.1.0
# has no element `free` and has both margins fixed.
.free_side <- function(m) if (is.null(m$free)) "none" else m$free

# Stop with a message when a function needs both margins.
.require_fixed <- function(m, fun) {
  if (.free_side(m) != "none") {
    stop(sprintf(paste0("%s needs both margins, but the %s margin is free. With one margin free, ",
                        "bvd_bounds() and bvd_attainable() give the range."), fun, m$free))
  }
  invisible(TRUE)
}

# Coerce the `x` argument of the user-facing functions.
.as_margins <- function(x) {
  if (inherits(x, "bvd_margins")) return(x)
  if (is.matrix(x) || inherits(x, "table") || is.data.frame(x)) return(bvd_margins(x))
  stop("`x` must be a two-way table (a matrix or a `table`) or the result of bvd_margins().")
}

# Whole-number test, exact: counts are entered as whole numbers, not computed.
.is_whole <- function(v) v == round(v)

# Numbers must be finite and nonnegative.
.check_numbers <- function(v, what) {
  if (!is.numeric(v)) stop(what, " must be numeric.")
  if (any(!is.finite(v))) stop(what, " has missing or infinite entries.")
  if (any(v < 0)) stop(what, " has negative entries.")
  invisible(TRUE)
}

# The rule that tells counts from probabilities: a type given by the caller
# is used; otherwise entries that sum to one are probabilities, whole numbers
# with a larger total are counts, and anything else is refused.
.decide_type <- function(type, whole, total, what, both_one = abs(total - 1) <= 1e-8) {
  if (type == "count") {
    if (!whole) stop("With `type = \"count\"` every entry must be a whole number",
                     if (what == "margins") " and the two totals must be equal." else ".")
    return("count")
  }
  if (type == "probability") return("probability")
  if (both_one) return("probability")
  if (whole && total > 1) return("count")
  stop("Cannot tell whether the ", what, " hold", if (what == "table") "s" else "",
       " counts or probabilities: the entries are not all whole numbers and do not sum to one. ",
       "Give `type = \"count\"` or `type = \"probability\"`.")
}

# Scores: numeric, finite, strictly increasing, one per category.
.check_scores <- function(s, len, name) {
  if (is.null(s)) return(as.numeric(seq_len(len)))
  if (!is.numeric(s) || length(s) != len || any(!is.finite(s))) {
    stop(sprintf("`%s` must hold %d finite numbers, one per category.", name, len))
  }
  if (len > 1L && any(diff(s) <= 0)) stop(sprintf("`%s` must be strictly increasing.", name))
  as.numeric(s)
}

# Give a table the category names of the margins, if there are any.
.with_names <- function(tab, m) {
  if (!is.null(m$names_x) || !is.null(m$names_y)) dimnames(tab) <- list(m$names_x, m$names_y)
  tab
}

# A margin given as probabilities or as weights, turned into probabilities. A
# vector that already sums to one exactly is kept as given, so that a margin
# stated in exact binary fractions is not changed in its last place. Any other
# vector is divided by its largest entry first, so that huge weights cannot
# overflow, and then by its sum.
.normalize <- function(v) {
  if (sum(v) == 1) return(v)
  v <- v / max(v)
  v / sum(v)
}

# How the input was read, for the printed results.
.type_text <- function(m) {
  if (m$type == "count") {
    sprintf("a table of counts, %s subjects", format(m$n, big.mark = ","))
  } else {
    "a probability distribution"
  }
}
