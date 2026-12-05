# ==============================================================================
# File: bvd_tau.R
# Purpose: Kendall's tau, the one coefficient of the package that is not
#   linear in the table at fixed margins. Its numerator is the quadratic form
#       T(P) = sum_ij P_ij sum_kl sgn(i - k) sgn(j - l) P_kl,
#   the probability that two independent draws from P are concordant minus the
#   probability that they are discordant. Tau-a is T, and tau-b is
#   T / sqrt(d_X d_Y) with the tie factors d_X = 2 sum_{i<k} p_i p_k and d_Y
#   likewise, which the margins fix. This file holds the measure object, its
#   value, and its range over the tables with given margins, which bvd_bounds()
#   passes here:
#   - nothing held: T at the two Frechet tables (Tchen 1980);
#   - one variable with two occupied categories: T is linear at fixed margins,
#     T(P) = 2 sum_ij f_i h_j P_ij with f_i = P(X < i) - P(X > i) and h_j
#     likewise, so the linear and integer programs of the package apply;
#   - neither variable binary, something held, distributions: a spatial branch
#     and bound on the eigen-coordinates of T on the changes of a table that
#     keep its margins (secants for the coordinates with a positive
#     eigenvalue, tangent cuts for those with a negative one), whose two
#     bounds of each end are computed in floating point.
#
# EXPORTED FUNCTIONS:
#   - bvd_tau()              Kendall's tau-a or tau-b, as a measure object
#
# INTERNAL HELPERS:
#   - .is_tau()              Is a measure (or a short name) Kendall's tau?
#   - .any_tau()             Does a measure, or a list of them, name tau?
#   - .tau_refuse()          The messages of the uses that are not offered
#   - .tau_T()               T(P) by cumulative sums, O(r c)
#   - .tau_ties()            The tie factor 2 sum_{i<k} p_i p_k of a margin
#   - .tau_value()           Tau-a or tau-b at a table of proportions
#   - .tau_den()             The factor that turns T into the coefficient
#   - .tau_bounds()          bvd_bounds() for Kendall's tau
#   - .tau_frechet_part()    The ends at the two Frechet tables
#   - .tau_linear_bind()     The linear binding of T with a binary variable
#   - .tau_linear_part()     The ends by the linear or integer programs
#   - .tau_bb_part()         Both ends by the branch and bound
#   - .tau_bb_setup()        The polytope and the eigen-coordinates, once
#   - .tau_bb_end()          One end of the branch and bound
#   - .tau_lp()              One linear program of the branch and bound
#   - .tau_frechet_report()  Values of tau at the two Frechet tables
#   - .tau_show()            The lines of the print method for a computed end
#   - .tau_near_constant()   Tau-b with a variable constant up to the tolerance

#################### EXPORTED MAIN FUNCTIONS ####################

#' Kendall's tau
#'
#' Kendall's tau is a dependence measure that compares pairs of subjects.
#' Tau-a is the probability that two subjects drawn at random are concordant,
#' that is, ordered the same way by the two variables, minus the probability
#' that they are discordant. Tau-b divides this difference by a normalizing
#' factor that the margins fix. `bvd_tau()` creates tau-a or tau-b as the
#' measure to compute or to bound. [bvd_value()] computes its value on a
#' table. [bvd_bounds()] computes its range over the tables with given
#' margins, either alone or with other measures held fixed. Kendall's tau can
#' also be named by the short names `"tau_a"` and `"tau_b"`.
#'
#' @param type `"a"` (the default) for tau-a, `"b"` for tau-b.
#'
#' @return An object of class `bvd_measure`.
#'
#' @details
#' Let \eqn{P_{ij}} denote the proportion of subjects that the first variable
#' puts in category \eqn{i} and the second variable puts in category \eqn{j},
#' and let \eqn{p_i} and \eqn{q_j} denote the two margins. The numerator of
#' Kendall's tau is
#' \deqn{T(P) = \sum_{i,j} P_{ij} \sum_{k,l} \mathrm{sgn}(i - k)\,
#'   \mathrm{sgn}(j - l)\, P_{kl}.}
#' This is the probability that two subjects drawn independently from
#' \eqn{P} are concordant minus the probability that they are discordant.
#' Tau-a is \eqn{T(P)}, and tau-b is \eqn{T(P) / \sqrt{d_X d_Y}}, with the tie
#' factors \eqn{d_X = 2 \sum_{i < k} p_i p_k} and
#' \eqn{d_Y = 2 \sum_{j < l} q_j q_l}. Tau uses only the order of the
#' categories, not their scores.
#'
#' **A contingency table.** For a contingency table, that is, a table of
#' counts \eqn{N} of \eqn{n} subjects, the value of tau-a is
#' \eqn{T(N / n)}, and tau-b divides it by \eqn{\sqrt{d_X d_Y}} of the
#' table's margins. Here
#' the two subjects are drawn with replacement, so a subject can be paired
#' with itself, which counts as a tie. Let \eqn{C} and \eqn{D} be the numbers
#' of concordant and of discordant pairs of distinct subjects. Then
#' \eqn{T(N / n) = 2 (C - D) / n^2}. The sample tau-a over the
#' \eqn{n (n - 1) / 2} pairs of distinct subjects, \eqn{(C - D) / \{n (n -
#' 1) / 2\}}, is therefore \eqn{n / (n - 1)} times the value returned. Tau-b
#' is the same in both conventions. It equals
#' `stats::cor(x, y, method = "kendall")` on the \eqn{n} pairs of ratings.
#'
#' **Where tau is offered.** Tau is quadratic in the joint distribution, not
#' linear. Therefore, the package offers it as the measure of [bvd_value()]
#' and of [bvd_bounds()] only. It cannot be held fixed (in `given`).
#' [bvd_region()], [bvd_table()], [bvd_attainable()], and
#' [bvd_superadditive()] do not accept it, and [bvd_bounds()] does not accept
#' it when one margin is free. Each of these uses stops with a message. Tau-b
#' is not defined when all subjects of one variable fall in one category.
#'
#' The section "Kendall's tau" of the help of [bvd_bounds()] describes how
#' the range of tau is computed.
#'
#' **The checks of a returned table.** When the range is computed by the
#' branch-and-bound algorithm, the field `search` of a result of
#' [bvd_bounds()] gives the `violation` of each end. This is the largest
#' violation of a row of the program as the package prepares it, computed at
#' the solver's table before its negative cells are set to zero. The rows are
#' of three kinds: the cells, which must be nonnegative; the margins, in
#' probabilities; and the held conditions. A held condition enters after its
#' row and column effects are removed, after it is divided by its largest
#' coefficient, and after it is divided by the total mass. A table is offered
#' to the search only when this violation is at most \eqn{10^{-9}}.
#'
#' The table is then checked against the conditions as given, with
#' allowances of their own. Each margin must be within `tol` of its value,
#' relative to that value. Each held condition, as written, must hold within
#' `tol` in the units of its measure plus \eqn{10^{-12}} times the sum of the
#' absolute values of its terms. Each held measure must be within
#' \eqn{4\,\mathrm{tol} \max(1, |l|)} of each limit \eqn{l}. Therefore,
#' `violation` describes the program that was solved, not how closely the
#' returned table meets the conditions as given. The fields `held_lower` and
#' `held_upper` give the held measures at the two tables.
#'
#' **Tau-b with a variable constant up to the tolerance.** Tau-b divides by
#' \eqn{\sqrt{d_X d_Y}}. Suppose that \eqn{\min(d_X, d_Y)} is at most
#' \eqn{100 \times 2 (4\,\mathrm{tol} + 10^{-9})}. Then a mass of the size of
#' these allowances can change tau-b by much more than `tol`. In this case,
#' [bvd_bounds()] with a measure held fixed reports both ends of the range of
#' tau-b for probability distributions as `"unresolved"`, with a note. A
#' smaller `tol` may resolve them, unless
#' \eqn{\min(d_X, d_Y) \le 2 \times 10^{-7}}.
#'
#' @references
#' Tchen, A. H. (1980). Inequalities for distributions with given marginals.
#' *The Annals of Probability*, 8(4), 814-827.
#'
#' @seealso [bvd_bounds()], [bvd_measures]
#'
#' @examples
#' tab <- ms_diagnosis$winnipeg
#' bvd_value(tab, bvd_tau())         # tau-a, two subjects drawn with replacement
#' bvd_value(tab, bvd_tau("b"))      # tau-b
#'
#' # tau-b equals the sample coefficient of the 149 pairs of ratings
#' x <- rep(row(tab), tab); y <- rep(col(tab), tab)
#' stats::cor(x, y, method = "kendall")
#'
#' # the range of tau-b that the two margins allow
#' bvd_bounds(tab, "tau_b")
#' @export
bvd_tau <- function(type = c("a", "b")) {
  type <- match.arg(type)
  structure(list(kind = "tau", type = type,
                 label = if (type == "a") "Kendall's tau-a" else "Kendall's tau-b",
                 short = if (type == "a") "tau_a" else "tau_b", square = FALSE),
            class = "bvd_measure")
}

#################### INTERNAL HELPER FUNCTIONS ####################

# ---- the coefficient ---------------------------------------------------------

# Is `measure` Kendall's tau (an object, or the short names "tau_a" and "tau_b")?
# Anything else, including an unknown name, is left to .as_measure().
.is_tau <- function(measure) {
  if (inherits(measure, "bvd_measure")) return(identical(measure$kind, "tau"))
  is.character(measure) && length(measure) == 1L && measure %in% c("tau_a", "tau_b")
}

# Does `x` (one measure, a character vector of short names, or a list of
# measures) name Kendall's tau?
.any_tau <- function(x) {
  if (inherits(x, "bvd_measure")) return(.is_tau(x))
  if (is.character(x)) return(any(x %in% c("tau_a", "tau_b")))
  is.list(x) && any(vapply(x, .is_tau, logical(1)))
}

# The message of each use of Kendall's tau that the package does not offer.
# `where` names the use. Every message says why and what is offered instead.
.tau_refuse <- function(where) {
  offered <- "Kendall's tau is offered as the coefficient of bvd_value() and of bvd_bounds()."
  msg <- switch(where,
    given = paste("Kendall's tau cannot be held fixed: it is a quadratic function of the table,",
                  "so holding it is a condition that is not convex, which the programs of the",
                  "package cannot impose. Hold a linear coefficient instead.", offered),
    region = paste("bvd_region() does not offer Kendall's tau: the region of two coefficients is",
                   "computed for coefficients that are linear in the table.", offered),
    table = paste("bvd_table() does not offer Kendall's tau: a table with a given value of tau",
                  "is a condition that is not linear in the table.", offered),
    attainable = paste("bvd_attainable() does not offer Kendall's tau: its values on tables of counts",
                       "are not listed by the package.", offered),
    free = paste("Kendall's tau is not offered with a free margin: its range is computed for two",
                 "given margins. Give both margins."),
    count = paste("For tables of counts, the range of Kendall's tau with a side condition is",
                  "computed only when one variable has two occupied categories. Use",
                  "`tables = \"probability\"` for the range over probability distributions,",
                  "which holds every table of counts that meets the condition, divided by n."),
    bind = paste("Kendall's tau is not linear in the table, which this function needs.", offered))
  stop(msg, call. = FALSE)
}

# T(P) = sum over ordered pairs of cells of sgn(i - k) sgn(j - l) P_ij P_kl,
# by cumulative sums in O(r c). By the symmetry of the pairs, the pairs in
# which (k, l) lies below and to the left of (i, j) count as many as those
# above and to the right, and likewise for the discordant pairs, so
#   T = 2 sum_ij P_ij (LL_ij - UL_ij),
# with LL_ij = sum_{k < i, l < j} P_kl and UL_ij = sum_{k < i, l > j} P_kl.
# Every partial sum is an exclusive prefix or suffix sum built by adding, never
# an inclusive sum minus its last term, which loses a small term that follows
# a large one.
.tau_T <- function(P) {
  P <- as.matrix(P)
  r <- nrow(P); k <- ncol(P)
  if (r < 2L || k < 2L) return(0)                     # every pair is tied in one variable
  above <- rbind(0, apply(P, 2L, cumsum)[-r, , drop = FALSE])   # sum_{k < i} P_kl, by column l
  pre <- t(apply(above, 1L, cumsum))                   # sum_{k < i, l <= j}, by adding
  LL <- cbind(0, pre[, -k, drop = FALSE])              # sum_{k < i, l < j}
  suf <- t(apply(above[, k:1, drop = FALSE], 1L, cumsum))   # column m: sum_{k < i, l > k - m}
  UL <- cbind(suf[, (k - 1L):1, drop = FALSE], 0)     # sum_{k < i, l > j}
  2 * sum(P * (LL - UL))
}

# The tie factor of a margin, d = 2 sum_{i < k} p_i p_k: the probability that
# two independent draws differ. Computed in this form, not as 1 - sum p_i^2,
# which loses digits when one category holds almost all the mass, and with
# the exclusive prefix sums sum_{k < i} p_k built by adding, not as
# cumsum(p) - p, which loses the rare categories before a dominant one.
.tau_ties <- function(p) 2 * sum(p * c(0, cumsum(p[-length(p)])))

# The factor that turns T into the coefficient: 1 for tau-a, sqrt(d_X d_Y) for
# tau-b, computed as sqrt(d_X) sqrt(d_Y) so that the product of two small
# tie factors does not underflow (stops when tau-b is not defined).
.tau_den <- function(ms, px, py) {
  if (ms$type == "a") return(1)
  dx <- .tau_ties(px); dy <- .tau_ties(py)
  if (!(dx > 0 && dy > 0)) {
    stop("Kendall's tau-b is not defined for these margins: one variable has a single category ",
         "with all the subjects.", call. = FALSE)
  }
  sqrt(dx) * sqrt(dy)
}

# Tau-a or tau-b at a table of proportions P with margins px and py.
.tau_value <- function(ms, P, px = rowSums(P), py = colSums(P)) {
  .tau_T(P) / .tau_den(ms, px, py)
}

# ---- the range: dispatch --------------------------------------------------------

# bvd_bounds() for Kendall's tau (fixed margins; bvd_bounds() refuses a free
# margin before it calls this). Returns a bvd_bounds object with the fields of
# version 0.2.0 and, in each part, `outer_lower` and `outer_upper` (the outer
# bounds; equal to `lower` and `upper` when an end is attained), and, for the
# branch and bound, `search`, one row per end. The top level adds `method`.
.tau_bounds <- function(m, ms, given, at, tables, tol, timeout, node_limit) {
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0) {
    stop("`tol` must be one positive number.")
  }
  if (!is.numeric(node_limit) || length(node_limit) != 1L || is.na(node_limit) || node_limit < 1 ||
      (is.finite(node_limit) && node_limit != round(node_limit))) {
    stop("`node_limit` must be one whole number of at least 1 (Inf for no limit).")
  }
  if (!is.numeric(timeout) || length(timeout) != 1L || is.na(timeout) || timeout <= 0) {
    stop("`timeout` must be one positive number of seconds (Inf for no limit).")
  }
  conds <- .conditions(m, given, at)             # a held tau stops here
  den <- .tau_den(ms, m$px, m$py)
  # tau-b for distributions with a side condition, when a variable is constant
  # up to the tolerance: both ends unresolved (NULL when this does not apply)
  near_constant <- if (length(conds)) .tau_near_constant(ms, m$px, m$py, tol) else NULL
  mm <- .mass_margins(m)
  binary <- min(sum(mm$x > 0), sum(mm$y > 0)) <= 2L
  want_prob <- tables != "count"
  want_count <- m$type == "count" && tables != "probability"
  notes <- character(0); imposed <- NULL
  prob <- NULL; cnt <- NULL
  if (!length(conds)) {
    # ---- nothing held: the two Frechet tables (Tchen 1980) ----
    method <- "frechet"
    if (want_prob) prob <- .tau_frechet_part(ms, m, integer = FALSE, tol = tol)
    if (want_count) cnt <- .tau_frechet_part(ms, m, integer = TRUE, tol = tol)
  } else if (binary) {
    # ---- one variable binary: T is linear, the programs of the package ----
    method <- "linear"
    b <- .tau_linear_bind(ms, m, den)
    if (want_prob && !is.null(near_constant)) {
      e <- .empty_ends("unresolved"); e$message <- near_constant
      prob <- .tau_linear_part(e)
    } else if (want_prob) {
      prob <- .tau_linear_part(.solve_ends(b, m, .rows_probability(conds, m, tol = tol), conds,
                                           integer = FALSE, timeout = Inf, tol = tol))
    }
    if (want_count) {
      rc <- .rows_count(conds, m, tol = tol)
      notes <- c(notes, rc$notes); imposed <- rc$imposed
      cnt <- if (rc$infeasible) .tau_linear_part(.empty_ends("infeasible")) else
        .tau_linear_part(.solve_ends(b, m, rc$rows, conds, integer = TRUE, timeout = timeout, tol = tol))
    }
  } else {
    # ---- neither binary, something held: the branch and bound ----
    method <- "branch_and_bound"
    if (tables == "count") .tau_refuse("count")
    prob <- .tau_bb_part(ms, m, conds, den, tol, timeout, node_limit, refuse = near_constant)
    if (m$type == "count" && tables == "auto") {
      notes <- c(notes, paste("Tables of counts: the range of Kendall's tau with a side condition is",
                              "not computed when neither variable has two occupied categories. The",
                              "range for probability distributions holds every table of counts that",
                              "meets the condition, divided by n."))
    }
  }
  for (part in list(prob, cnt)) notes <- c(notes, part$message)
  observed <- if (!is.null(m$observed)) .tau_value(ms, m$observed / sum(m$observed), m$px, m$py) else NULL
  out <- list(label = ms$label, stat_label = NULL, has_stat = FALSE,
              probability = prob, count = cnt, observed = observed, observed_stat = NULL,
              frechet = .tau_frechet_report(ms, m, conds, if (!is.null(prob)) prob else cnt, den, tol),
              conditions = .held_at_count(.describe_conditions(conds, m, imposed), cnt),
              notes = unique(notes), margins = m, method = method)
  class(out) <- "bvd_bounds"
  out
}

# The two ends at the Frechet tables, nothing held: the maximum of T over the
# tables with given margins is at the upper Frechet table and the minimum at
# the lower one (Tchen 1980). For count margins the tables are
# built from the counts and are tables of counts. Each table is checked by
# .check_solution() before it is reported.
.tau_frechet_part <- function(ms, m, integer, tol) {
  tot <- .mass(m); mm <- .mass_margins(m)
  k <- length(mm$y)
  tabs <- list(lower = .frechet_upper(mm$x, rev(mm$y))[, rev(seq_len(k)), drop = FALSE],
               upper = .frechet_upper(mm$x, mm$y))
  ends <- lapply(tabs, function(X) {
    chk <- .check_solution(X, numeric(0), m, NULL, integer, tol)
    if (!chk$ok) {
      return(list(status = "unresolved", value = NA_real_, table = NULL, residual = chk$residual,
                  message = paste("the Frechet tables cannot be computed accurately for these margins:",
                                  chk$message)))
    }
    P <- chk$table / tot
    list(status = "optimal", value = .tau_value(ms, P, m$px, m$py),
         table = .with_names(if (integer) chk$table else P, m), residual = chk$residual, message = NULL)
  })
  res <- c(ends$lower$residual, ends$upper$residual); res <- res[!is.na(res)]
  ok <- function(e) e$status == "optimal"
  list(status = c(lower = ends$lower$status, upper = ends$upper$status),
       lower = ends$lower$value, upper = ends$upper$value,
       table_lower = ends$lower$table, table_upper = ends$upper$table,
       stat_lower = NULL, stat_upper = NULL, t_lower = NULL, t_upper = NULL,
       held_lower = if (ok(ends$lower)) .held_values(list(), NULL) else NULL,
       held_upper = if (ok(ends$upper)) .held_values(list(), NULL) else NULL,
       residual = if (length(res)) max(res) else NA_real_,
       message = unique(c(ends$lower$message, ends$upper$message)),
       outer_lower = ends$lower$value, outer_upper = ends$upper$value)
}

# The binding of tau when one variable has at most two occupied categories.
# With P0 = p q' and D = P - P0, T(P) = T(P0) + 2 P0' S P - 2 T(P0) + D' S D
# for the matrix S of the signs of the pairs of cells; T(P0) = 0, and
# (S P0)_ij = f_i h_j with f_i = P(X < i) - P(X > i), h_j = P(Y < j) - P(Y > j),
# so T(P) = 2 sum_ij f_i h_j P_ij + D' S D. With two occupied rows, D has the
# rows d and -d (zero column sums), and D' S D = 2 sum_jl d_j d_l sgn(j - l),
# which is zero because sgn(j - l) is odd; the same holds for two occupied
# columns. So at fixed margins T is linear. The coefficient is A + B sum(G P)
# with G = f h', A = 0 and B = 2 / den. For count margins f_i = fn_i / n with
# the whole numbers fn_i = (subjects below i) - (subjects above i), so
# S = fn hn' is a whole-number statistic, |S_ij| <= n^2: the coefficient of a
# count table N is 0 + (2 / (n^2 den)) sum(S N) / n. S is offered only when
# every sum(S N), at most n^3 in size, is exact in double precision.
.tau_linear_bind <- function(ms, m, den) {
  # below minus above, P(X < i) - P(X > i), from exclusive prefix and suffix
  # sums built by adding
  side <- function(p) c(0, cumsum(p[-length(p)])) - c(rev(cumsum(rev(p[-1L]))), 0)
  out <- list(label = ms$label, short = ms$short, G = outer(side(m$px), side(m$py)),
              A = 0, B = 2 / den, S = NULL, SA = NA_real_, SB = NA_real_, d0 = 0, d1 = 1,
              stat_label = NULL)
  if (m$type == "count" && m$n^3 < 2^52) {
    fn <- side(m$count_x); hn <- side(m$count_y)       # whole numbers, exactly
    out$G <- outer(fn / m$n, hn / m$n)
    out$S <- outer(fn, hn); out$SA <- 0; out$SB <- 2 / (m$n^2 * den)
  }
  out
}

# A part of a result from .solve_ends() with the linear binding of tau: the
# displayed statistic is not part of a result for tau, and the outer bounds
# of an attained end are its values.
.tau_linear_part <- function(part) {
  part$stat_lower <- part$stat_upper <- part$t_lower <- part$t_upper <- NULL
  part$outer_lower <- part$lower; part$outer_upper <- part$upper
  part
}

# Values of tau at the two Frechet tables, whether each meets the side
# conditions, and which end of the range `ref` it attains (NA when an end of
# `ref` is not attained, as for an end of the branch and bound).
.tau_frechet_report <- function(ms, m, conds, ref, den, tol) {
  k <- length(m$py)
  tabs <- list(lower = .frechet_upper(m$px, rev(m$py))[, rev(seq_len(k)), drop = FALSE],
               upper = .frechet_upper(m$px, m$py))
  vals <- vapply(tabs, function(P) .tau_T(P) / den, numeric(1))
  ok <- vapply(tabs, function(P) .held_ok(conds, P, 4 * tol), logical(1))
  attains <- rep(NA_character_, 2L)
  if (!is.null(ref) && all(ref$status == "optimal")) {
    near <- function(v, e) abs(v - e) <= 1e-7 * max(1, abs(e))
    for (j in 1:2) {
      lo <- ok[j] && near(vals[j], ref$lower); hi <- ok[j] && near(vals[j], ref$upper)
      attains[j] <- if (lo && hi) "both" else if (lo) "lower" else if (hi) "upper" else "neither"
    }
  }
  data.frame(table = c("lower", "upper"), value = unname(vals),
             satisfies_conditions = unname(ok), attains = attains, stringsAsFactors = FALSE)
}

# ---- the branch and bound ---------------------------------------------------------

# Both ends of tau by the branch and bound, for distributions with the held
# conditions `conds`. The search runs in T, with the tolerance tol * den on
# the gap, and its numbers are reported in the coefficient's units. Returns
# a part with the fields of version 0.2.0 (`lower` and `upper` are the values
# at the returned tables, the inner bounds), `outer_lower`, `outer_upper`
# and `search`. With `refuse` (a message), both ends are unresolved without a
# search, as when the setup cannot be built.
.tau_bb_part <- function(ms, m, conds, den, tol, timeout, node_limit, refuse = NULL) {
  rows <- .rows_probability(conds, m, tol = tol)
  setup <- if (is.null(refuse)) .tau_bb_setup(m, rows) else list(status = "unresolved", message = refuse)
  if (is.null(timeout) || !is.finite(timeout) || timeout <= 0) timeout <- Inf
  ends <- lapply(c(lower = "min", upper = "max"), function(sense) {
    if (!is.null(setup$status)) {
      return(list(status = setup$status, inner = NA_real_, outer = NA_real_, gap = NA_real_,
                  violation = NA_real_, nodes = 0L, seconds = 0, rejected = 0L, table = NULL,
                  residual = NA_real_, message = setup$message))
    }
    .tau_bb_end(setup, sense, m, rows, conds, tolT = tol * den, tol = tol, timeout = timeout,
                node_limit = node_limit)
  })
  tot <- .mass(m)
  coef <- function(v) v / den                                  # T to the coefficient
  tab <- function(e) if (is.null(e$table)) NULL else .with_names(e$table / tot, m)
  held <- function(e) if (is.null(e$table)) NULL else .held_values(conds, e$table / tot)
  res <- c(ends$lower$residual, ends$upper$residual); res <- res[!is.na(res)]
  st <- c(lower = ends$lower$status, upper = ends$upper$status)
  msg <- unique(c(ends$lower$message, ends$upper$message))
  rej <- ends$lower$rejected + ends$upper$rejected
  if (rej > 0L) {
    msg <- c(msg, sprintf(paste("the branch and bound rejected %d candidate table%s that did not",
                                "pass the checks of the margins and the side conditions"),
                          rej, if (rej == 1L) "" else "s"))
  }
  for (e in c("lower", "upper")) {
    if (st[[e]] %in% c("time_limit", "node_limit")) {
      msg <- c(msg, sprintf(paste("the %s end of Kendall's tau stopped at the %s before its gap met",
                                  "`tol`; its two bounds are those found so far"),
                            e, if (st[[e]] == "time_limit") "time limit (`timeout`)" else
                              "limit on the nodes (`node_limit`)"))
    }
  }
  list(status = st, lower = coef(ends$lower$inner), upper = coef(ends$upper$inner),
       table_lower = tab(ends$lower), table_upper = tab(ends$upper),
       stat_lower = NULL, stat_upper = NULL, t_lower = NULL, t_upper = NULL,
       held_lower = held(ends$lower), held_upper = held(ends$upper),
       residual = if (length(res)) max(res) else NA_real_, message = msg,
       outer_lower = coef(ends$lower$outer), outer_upper = coef(ends$upper$outer),
       search = data.frame(end = c("lower", "upper"), status = unname(st),
                           inner = coef(c(ends$lower$inner, ends$upper$inner)),
                           outer = coef(c(ends$lower$outer, ends$upper$outer)),
                           gap = coef(c(ends$lower$gap, ends$upper$gap)),
                           violation = c(ends$lower$violation, ends$upper$violation),
                           nodes = c(ends$lower$nodes, ends$upper$nodes),
                           seconds = c(ends$lower$seconds, ends$upper$seconds),
                           rejected = c(ends$lower$rejected, ends$upper$rejected),
                           stringsAsFactors = FALSE))
}

# The polytope C of the distributions that meet the conditions, in the units
# of the solver, and the eigen-coordinates of T on it. Shared by the two ends.
#
# The polytope. .build_model() of the solver layer drops the cells of
# categories with a zero total and the cells that a held combination of one
# sign at zero fixes at zero; it removes from every held row the row and
# column effects that the margins fix, shifts its limits by their constant,
# and only then divides the row by its largest coefficient. Its rows are in
# mass units (cells sum to n for count margins), and are divided here by the
# total, so that the cells are probabilities. The first rows of the model are
# the margins (every occupied row, every occupied column but the last), the
# rest the held rows. The cells get the box 0 <= P_ij <= min(p_i, q_j), which
# the margins imply.
#
# The decomposition. With P0 any table on the kept cells with the margins, a
# table P of C has P - P0 = N z for an orthonormal basis N of the changes
# that keep the margins, and
#   T(P) = -P0' S P0 + 2 P0' S P + z' M z,   M = N' S N,
# with S the matrix of the signs of the pairs of kept cells. With M = V L V',
# y = V' z = W' (P - P0), W = N V, the last term is sum_k lambda_k y_k^2. An
# eigenvalue counts as zero when |lambda| <= 1e-9 max(1, max_k |lambda_k|).
# P0 is the independence table when no cell is fixed at zero, and otherwise
# the solution of least norm of the margin equations on the kept cells; the
# identity above holds for any table with the margins.
.tau_bb_setup <- function(m, rows) {
  r <- length(m$px); k <- length(m$py); nc <- r * k
  mod <- .build_model("max", rep(0, nc), m, rows, integer = FALSE, aux = 0L, aux_upper = numeric(0))
  if (!is.null(mod$status)) return(list(status = mod$status, message = mod$message))
  tot <- .mass(m); mm <- .mass_margins(m)
  idx <- mod$idx; nv <- mod$nv
  ri <- as.vector(row(matrix(0, r, k)))[idx]; ci <- as.vector(col(matrix(0, r, k)))[idx]
  A <- mod$mat; lhs <- mod$lhs / tot; rhs <- mod$rhs / tot
  n_marg <- sum(mm$x > 0) + sum(mm$y > 0) - 1L
  Am <- A[seq_len(n_marg), , drop = FALSE]; bm <- lhs[seq_len(n_marg)]
  # an orthonormal basis of {D : Am D = 0} by a complete QR decomposition of t(Am)
  dec <- qr(t(Am)); rk <- dec$rank
  Q <- qr.Q(dec, complete = TRUE)
  N <- if (rk < nv) Q[, (rk + 1L):nv, drop = FALSE] else matrix(0, nv, 0L)
  full_grid <- nv == sum(mm$x > 0) * sum(mm$y > 0)
  P0 <- if (full_grid) mm$x[ri] * mm$y[ci] / tot^2 else {
    # least-norm solution: Am[piv, ] = R' Q', so P0 = Q1 z with R11' z = b[piv]
    piv <- dec$pivot[seq_len(rk)]
    R11 <- qr.R(dec)[seq_len(rk), seq_len(rk), drop = FALSE]
    as.vector(Q[, seq_len(rk), drop = FALSE] %*% forwardsolve(t(R11), bm[piv]))
  }
  if (max(abs(Am %*% P0 - bm)) > 1e-9) {
    return(list(status = "unresolved",
                message = "the margin equations of the branch and bound could not be solved accurately"))
  }
  S <- outer(ri, ri, function(a, b) sign(a - b)) * outer(ci, ci, function(a, b) sign(a - b))
  if (ncol(N)) {
    ev <- eigen(crossprod(N, S %*% N), symmetric = TRUE)
    keep <- abs(ev$values) > 1e-9 * max(1, abs(ev$values))
    lam <- ev$values[keep]
    W <- N %*% ev$vectors[, keep, drop = FALSE]
  } else {
    lam <- numeric(0); W <- matrix(0, nv, 0L)
  }
  list(status = NULL, mod = mod, idx = idx, nv = nv, A = A, lhs = lhs, rhs = rhs,
       upper = pmin(mm$x[ri], mm$y[ci]) / tot, P0 = P0, S = S, lam = lam, W = W, tot = tot)
}

# One end of the branch and bound: the maximum (sense "max") or the minimum
# (sense "min") of T over C, the minimum as the maximum of -T. `tolT` is the
# gap in units of T at which the end is closed. Returns the inner bound (T at
# the incumbent, the best checked table), the outer bound, the gap, the
# status, `violation`, the counts of nodes and of rejected candidates, the
# seconds, the incumbent table (mass units, all cells) and the residual of
# the package's check of it.
# `violation` is the largest violation, by the solver's table of the
# incumbent before its negative cells are set to zero, of a row of the model
# as prepared by .build_model(): a negative cell, a margin (in probabilities),
# or a held row after its row and column effects are removed, it is divided
# by its largest coefficient and divided by the total mass. It does not
# measure the conditions as given: those are checked by .check_solution()
# (margins within `tol` of each margin, relatively; each held row as written
# within its tolerance, `tol` in the coefficient's units, plus 1e-12 times the
# sum of its absolute terms) and .held_ok() (each held coefficient within
# 4 tol times max(1, |limit|) of its limits), with allowances of their own.
#
# The relaxation at a node, with the box [l_k, u_k] on every y_k, is a linear
# program in (P, y, t): maximize c0 + 2 s P0' S P + sum_k s lambda_k t_k over C,
# y = W' (P - P0), l_k <= y_k <= u_k, t_k >= 0, and
#   s lambda_k > 0: t_k <= (l_k + u_k) y_k - l_k u_k (the secant, above y_k^2);
#   s lambda_k < 0: t_k >= 2 a y_k - a^2 for each tangent point a (below y_k^2).
# Its optimal value bounds s T over the node from above.
# The root box: the minimum and the maximum of each y_k over C, by two linear
# programs each, widened by 1e-9; an infeasible root program means C is empty.
# The root starts with five tangent points evenly spaced on each interval of a
# coordinate with s lambda_k < 0. The tangent rounds: after each solve, a
# tangent at the solution's y_k is added wherever lambda_k t_k overstates
# lambda_k y_k^2 by more than 1e-9, and the node is solved again, at most 50
# solves for a node. A failed solve ends the rounds: the node keeps its last
# successful solve, or, when none succeeded, its parent's bound.
# The candidate of a node is the table of its last successful solve. It
# becomes the incumbent only if it meets the constraints of the model within
# 1e-9 (the solver's feasibility tolerance), passes .check_solution() and
# .held_ok() (the package's checks, the held coefficients in their own units),
# and T at the table returned beats the incumbent; otherwise it is counted as
# rejected.
# A node is closed when its bound is at most incumbent + tolT, or when no
# coordinate has s lambda_k > 0; otherwise it is split on the coordinate with
# s lambda_k > 0 whose secant overstates the most, at y_k / 2 + (l_k + u_k) / 4
# kept within the middle 80 percent of the interval (after a failed first
# solve: the widest such coordinate, at its midpoint). Nodes are taken best
# first. The time limit (from the start of the end, root included) and the
# node limit are checked before each node, and each linear program gets the
# time that is left. The outer bound is the largest of the incumbent and the
# bounds of the closed and the open nodes.
.tau_bb_end <- function(setup, sense, m, rows, conds, tolT, tol, timeout, node_limit,
                        cut_tol = 1e-9, max_cut_rounds = 50L) {
  t_start <- proc.time()[["elapsed"]]
  deadline <- t_start + timeout
  feas <- 1e-9                                         # the solver's feasibility tolerance
  sg <- if (sense == "max") 1 else -1
  nv <- setup$nv; A <- setup$A; lhs <- setup$lhs; rhs <- setup$rhs
  P0 <- setup$P0; S <- sg * setup$S; lam <- sg * setup$lam; W <- setup$W
  K <- length(lam)
  pos <- which(lam > 0); neg <- which(lam < 0)
  c0 <- -sum(P0 * (S %*% P0))                          # the constant of s T
  Lin <- as.vector(2 * S %*% P0)                       # the linear part of s T in P
  tot <- setup$tot
  r <- length(m$px); k <- length(m$py)

  # ---- the incumbent and its checks ----
  best <- -Inf; best_X <- NULL; best_viol <- NA_real_; best_res <- NA_real_
  rejected <- 0L; nodes <- 0L
  offer <- function(x) {
    v <- x[seq_len(nv)]
    Av <- as.vector(A %*% v)
    viol <- max(0, lhs - Av, Av - rhs, -v)
    X <- matrix(0, r, k); X[setup$idx] <- v * tot       # mass units, all cells
    chk <- if (viol <= feas) .check_solution(X, numeric(0), m, rows, FALSE, tol) else NULL
    if (is.null(chk) || !chk$ok || !.held_ok(conds, chk$table / tot, 4 * tol)) {
      rejected <<- rejected + 1L
      return(invisible())
    }
    tv <- sg * .tau_T(chk$table / tot)                 # s T at the table returned
    if (tv > best) { best <<- tv; best_X <<- chk$table; best_viol <<- viol; best_res <<- chk$residual }
  }
  finish <- function(reason, outer, message = NULL) {
    ok <- is.finite(best) && is.finite(outer) && outer >= best
    status <- if (reason %in% c("infeasible", "unresolved")) reason else
      if (ok && outer - best <= tolT) "gap_met" else
        if (reason %in% c("time_limit", "node_limit")) reason else "unresolved"
    if (status == "unresolved" && is.null(message) && reason == "done") {
      message <- if (!is.finite(best)) "the branch and bound found no table that passes the checks" else
        "the branch and bound ended without meeting its tolerance"
    }
    keep <- !(status == "infeasible")
    list(status = status,
         inner = if (keep && is.finite(best)) sg * best else NA_real_,
         outer = if (keep && is.finite(outer)) sg * outer else NA_real_,
         gap = if (keep && ok) outer - best else NA_real_,
         violation = if (keep) best_viol else NA_real_, nodes = nodes,
         seconds = proc.time()[["elapsed"]] - t_start, rejected = rejected,
         table = if (keep) best_X else NULL, residual = if (keep) best_res else NA_real_,
         message = message)
  }
  lp <- function(L, lower, upper, Amat, lo, hi) .tau_lp(L, lower, upper, Amat, lo, hi, deadline)
  failure <- "a linear program of the branch and bound failed"

  # ---- no nonzero eigenvalue: s T is affine on C, one linear program ----
  if (K == 0L) {
    sol <- lp(Lin, rep(0, nv), setup$upper, A, lhs, rhs)
    if (sol$kind == "infeasible") return(finish("infeasible", NA_real_))
    if (sol$kind == "time") return(finish("time_limit", NA_real_))
    if (sol$kind != "optimal") return(finish("unresolved", NA_real_, failure))
    nodes <- 1L
    offer(sol$x)
    return(finish("done", max(best, sol$value + c0)))
  }

  # ---- the rows shared by every node: C and the links y = W'(P - P0) ----
  nvar <- nv + 2L * K
  off <- as.vector(crossprod(W, P0))
  Abase <- rbind(cbind(A, matrix(0, nrow(A), 2L * K)), cbind(-t(W), diag(K), matrix(0, K, K)))
  lbase <- c(lhs, -off); rbase <- c(rhs, -off)
  Lobj <- c(Lin, rep(0, K), lam)

  # ---- the root box of the coordinates y_k ----
  yl <- yu <- numeric(K)
  free_lower <- c(rep(0, nv), rep(-Inf, 2L * K)); free_upper <- c(setup$upper, rep(Inf, 2L * K))
  for (kk in seq_len(K)) {
    Lk <- c(rep(0, nv), replace(rep(0, K), kk, 1), rep(0, K))
    for (mx in c(FALSE, TRUE)) {
      sol <- lp(if (mx) Lk else -Lk, free_lower, free_upper, Abase, lbase, rbase)
      if (sol$kind == "infeasible") return(finish("infeasible", NA_real_))
      if (sol$kind == "time") return(finish("time_limit", NA_real_))
      if (sol$kind != "optimal") return(finish("unresolved", NA_real_, failure))
      if (mx) yu[kk] <- sol$value else yl[kk] <- -sol$value
    }
  }
  yl <- yl - 1e-9; yu <- yu + 1e-9                     # a margin for the solver's tolerance

  # ---- the relaxation at one node ----
  solve_node <- function(nl, nu, cuts) {
    n_rows <- length(pos) + sum(lengths(cuts[neg]))
    Ax <- matrix(0, n_rows, nvar); lh <- numeric(n_rows); rh <- numeric(n_rows); row <- 0L
    for (kk in pos) {                                  # t_k - (l + u) y_k <= -l u
      row <- row + 1L
      Ax[row, nv + K + kk] <- 1; Ax[row, nv + kk] <- -(nl[kk] + nu[kk])
      lh[row] <- -Inf; rh[row] <- -nl[kk] * nu[kk]
    }
    for (kk in neg) for (a in cuts[[kk]]) {            # t_k - 2 a y_k >= -a^2
      row <- row + 1L
      Ax[row, nv + K + kk] <- 1; Ax[row, nv + kk] <- -2 * a
      lh[row] <- -a^2; rh[row] <- Inf
    }
    lp(Lobj, c(rep(0, nv), nl, rep(0, K)), c(setup$upper, nu, rep(Inf, K)),
       rbind(Abase, Ax), c(lbase, lh), c(rbase, rh))
  }

  # ---- best-first search ----
  init_cuts <- vector("list", K)
  for (kk in neg) init_cuts[[kk]] <- seq(yl[kk], yu[kk], length.out = 5L)
  fathom_max <- -Inf                                   # the largest bound of the closed nodes
  open <- list(list(l = yl, u = yu, cuts = init_cuts)); open_ub <- Inf
  reason <- "done"
  repeat {
    if (!length(open)) break
    j <- which.max(open_ub)
    if (open_ub[j] <= best + tolT) {                   # every open node is closed by bound
      fathom_max <- max(fathom_max, open_ub)
      open <- list(); open_ub <- numeric(0)
      break
    }
    if (proc.time()[["elapsed"]] >= deadline) { reason <- "time_limit"; break }
    if (nodes >= node_limit) { reason <- "node_limit"; break }
    nd <- open[[j]]; ub <- open_ub[j]
    open[[j]] <- NULL; open_ub <- open_ub[-j]
    nodes <- nodes + 1L
    cuts <- nd$cuts; last_ok <- NULL; empty <- FALSE; timed_out <- FALSE
    for (round in seq_len(max_cut_rounds)) {
      sol <- solve_node(nd$l, nd$u, cuts)
      if (sol$kind == "infeasible") { empty <- TRUE; break }
      if (sol$kind == "time") { timed_out <- TRUE; break }
      if (sol$kind != "optimal") break
      last_ok <- sol
      if (!length(neg)) break
      y <- sol$x[nv + seq_len(K)]; tt <- sol$x[nv + K + seq_len(K)]
      over <- -lam[neg] * (y[neg]^2 - tt[neg])
      if (max(over) <= cut_tol) break
      for (kk in neg[over > cut_tol]) cuts[[kk]] <- c(cuts[[kk]], y[kk])
    }
    if (!is.null(last_ok)) offer(last_ok$x)            # the node's candidate table
    if (empty) next                                    # the node holds no table of C
    nub <- if (is.null(last_ok)) ub else min(ub, last_ok$value + c0)
    if (timed_out) {                                   # back to the open list, and stop
      open <- c(open, list(list(l = nd$l, u = nd$u, cuts = cuts))); open_ub <- c(open_ub, nub)
      reason <- "time_limit"
      break
    }
    if (nub <= best + tolT || !length(pos)) { fathom_max <- max(fathom_max, nub); next }
    # split on the coordinate whose secant overstates lambda_k y_k^2 the most
    if (!is.null(last_ok)) {
      y <- last_ok$x[nv + seq_len(K)]; tt <- last_ok$x[nv + K + seq_len(K)]
      kk <- pos[which.max(lam[pos] * (tt[pos] - y[pos]^2))]
      w <- nd$u[kk] - nd$l[kk]
      s <- 0.5 * y[kk] + 0.25 * (nd$l[kk] + nd$u[kk])
      s <- min(max(s, nd$l[kk] + 0.1 * w), nd$u[kk] - 0.1 * w)   # both children wide enough
    } else {
      kk <- pos[which.max(nd$u[pos] - nd$l[pos])]
      s <- 0.5 * (nd$l[kk] + nd$u[kk])
    }
    open <- c(open, list(list(l = nd$l, u = replace(nd$u, kk, s), cuts = cuts),
                         list(l = replace(nd$l, kk, s), u = nd$u, cuts = cuts)))
    open_ub <- c(open_ub, nub, nub)
  }
  outer <- max(best, fathom_max, if (length(open_ub)) max(open_ub) else -Inf)
  finish(reason, outer)
}

# One linear program of the branch and bound (always a maximum), through the
# solver call of the package (.highs_run(): one thread, a fixed seed, errors
# caught), with feasibility tolerances of 1e-9 and the time left before
# `deadline`. Any status other than optimal or the time limit is retried once
# without the presolve, as in .bvd_solve(), and so is "infeasible": the
# presolve can declare a node infeasible whose box is a few times 1e-9 wide
# (a held condition that leaves a single table), and an infeasible node is
# dropped, so the answer must be confirmed. The time left is computed once
# before each solve and passed as it is, and a solve is made only while it is
# positive. When the deadline passes before the confirming solve, the first
# answer is not used, whatever it was: the program is reported as "time", so
# that a node keeps its last valid bound and the end stops at the time limit.
# Returns kind "optimal" (with the solution x and the value), "infeasible"
# (both solves agree), "time" (the time ran out) or "failed".
.tau_lp <- function(L, lower, upper, Amat, lo, hi, deadline) {
  left <- function() deadline - proc.time()[["elapsed"]]
  tl <- left()
  if (tl <= 0) return(list(kind = "time"))
  mod <- list(objective = L, lower = lower, upper = upper, mat = Amat, lhs = lo, rhs = hi,
              types = rep("C", length(L)), maximum = TRUE)
  opts <- list(primal_feasibility_tolerance = 1e-9, dual_feasibility_tolerance = 1e-9)
  sol <- .highs_run(mod, c(opts, list(time_limit = tl)))
  if (!isTRUE(sol$status %in% c(7L, 13L))) {
    tl <- left()
    if (tl <= 0) return(list(kind = "time"))      # the promised second solve cannot be made
    sol <- .highs_run(mod, c(opts, list(time_limit = tl, presolve = "off")))
  }
  if (identical(sol$status, 8L)) return(list(kind = "infeasible"))
  if (identical(sol$status, 13L) || (!identical(sol$status, 7L) && left() <= 0)) return(list(kind = "time"))
  if (!identical(sol$status, 7L) || is.null(sol$primal_solution) ||
      length(sol$primal_solution) != length(L) || !is.finite(sol$objective_value)) {
    return(list(kind = "failed"))
  }
  list(kind = "optimal", x = sol$primal_solution, value = sol$objective_value)
}

# ---- printing ------------------------------------------------------------------------

# The lines of print.bvd_bounds() for a part computed by the branch and bound:
# both bounds of each end, its gap and its status, and what the bounds are.
.tau_show <- function(part, head, digits) {
  s <- part$search
  num <- function(v) if (is.na(v)) "NA" else .fmt(v, digits)
  if (all(s$status == "gap_met")) {
    cat(head, num(part$outer_lower), " to ", num(part$outer_upper),
        " (outer bounds, branch and bound)\n", sep = "")
  } else if (all(s$status == "infeasible")) {
    cat(head, "none: no such distribution has what is held fixed\n", sep = "")
    return(invisible())
  } else {
    cat(head, "computed by a branch and bound, not all ends settled\n", sep = "")
  }
  for (e in 1:2) {
    if (s$status[e] == "infeasible") {
      cat("    ", s$end[e], " end: infeasible\n", sep = "")
      next
    }
    if (is.na(s$inner[e]) && is.na(s$outer[e])) {
      cat("    ", s$end[e], " end: no bound found, ", s$status[e], ", ", s$nodes[e], " node",
          if (s$nodes[e] == 1L) "" else "s", "\n", sep = "")
      next
    }
    cat("    ", s$end[e], " end: outer bound ", num(s$outer[e]), ", inner bound ", num(s$inner[e]),
        " (at the table returned), gap ", if (is.na(s$gap[e])) "NA" else formatC(s$gap[e], format = "e", digits = 1),
        ", ", s$status[e], ", ", s$nodes[e], " node", if (s$nodes[e] == 1L) "" else "s", "\n", sep = "")
  }
  cat(strwrap(paste("These are computed bounds, not a proof: each end lies between its two",
                    "bounds only up to the tolerances of the solver, which works in floating point."),
              indent = 4, exdent = 4), sep = "\n")
  invisible()
}

# ---- tau-b with a variable constant up to the tolerance ----------------------------

# Tau-b divides T by sqrt(d_X d_Y). A distribution that the package accepts
# meets the conditions only up to allowances: 4 tol on a held coefficient, in
# its units, and 1e-9 on the cells and the margins. Moving a mass delta of
# that size can change T by up to about 4 delta (|dT| <= 2 |S P|' |dP|, with
# every |(S P)_ij| <= 1 and the |dP_ij| summing to at most 2 delta), and so
# tau-b by up to about 4 delta / min(d_X, d_Y). When a tie factor, about
# twice the mass outside the largest category, is itself of the order of
# delta, this is the whole range of tau-b. So, for tau-b with a side
# condition and for distributions, the ends are not computed when
# min(d_X, d_Y) is at most C * 2 * (4 tol + 1e-9), with the safety factor
# C = 100; at that limit the possible change is still about 2 / C = 0.02, far
# above `tol`. Returns the message of the two unresolved ends, or NULL when
# the rule does not apply. With nothing held, the ends are tau at the two
# Frechet tables, which have the margins up to roundoff and no allowance, so
# the rule is not needed there; tables of counts have exact margins and are
# not affected either.
.tau_near_constant <- function(ms, px, py, tol, C = 100) {
  if (ms$type != "b") return(NULL)
  d <- min(.tau_ties(px), .tau_ties(py))
  lim <- C * 2 * (4 * tol + 1e-9)
  if (d > lim) return(NULL)
  sprintf(paste("one variable is constant up to the tolerance: its probability that two draws differ,",
                "%s, is at most %s, %d times twice the allowance with which a returned distribution meets",
                "the conditions (4 tol on a held coefficient plus 1e-9 on the cells and the margins).",
                "A distribution within that allowance can then have a tau-b that differs from the true",
                "end by much more than `tol`, so both ends of tau-b are unresolved; %s"),
          format(d, digits = 3), format(lim, digits = 3), as.integer(C),
          # the limit is at least C * 2 * 1e-9 whatever `tol` is
          if (d > C * 2 * 1e-9) "a smaller `tol` may resolve them" else
            "no `tol` resolves them, since the allowance of 1e-9 on the cells and the margins alone is too large")
}
