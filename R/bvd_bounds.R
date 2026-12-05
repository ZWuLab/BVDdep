# ==============================================================================
# File: bvd_bounds.R
# Purpose: The attainable range of a coefficient over all tables with given
#   margins, with or without side conditions on other coefficients, for
#   probability distributions and for whole-number count tables.
#
# EXPORTED FUNCTIONS:
#   - bvd_bounds()         The two ends of the range and tables that attain them
#   - print.bvd_bounds()   Print the result with its units
#
# INTERNAL HELPERS:
#   - .solve_ends()        Solve the minimum and the maximum, ordered by value
#   - .describe_conditions() Text and data of the side conditions as imposed
#   - .held_at_count()     The held values at the count tables, per condition
#   - .frechet_report()    Values at the two Frechet tables
#   - .fmt()               Number formatting for the print method

#################### EXPORTED MAIN FUNCTIONS ####################

#' The attainable range of a dependence measure for given margins
#'
#' Computes the smallest and the largest value that a dependence measure can
#' take over all two-way tables with the given margins, with a table that
#' attains each bound. One or more other measures can be held fixed as well:
#' at the value in the table, at a stated value, within an interval, or at a
#' value as printed in a report. The function then answers the question: given
#' the margins and the reported numbers, what can this measure still be? When
#' only one margin is known, see the section "One known margin".
#'
#' @param x A two-way table (a numeric matrix or a `table`) or the result of
#'   [bvd_margins()]. When nothing else is held fixed, the bounds depend on `x`
#'   only through its margins. However, a measure in `given` without a value
#'   in `at` is held at the value that it has in the table `x`, so then the
#'   table matters as well. If `x` is a table, the value of the measure in it
#'   is reported as the observed value.
#' @param measure The measure to bound, given by a short name or by an
#'   object. The short names are `"agreement"`, `"kappa"`, `"kappa_linear"`,
#'   `"kappa_quadratic"`, `"rho"`, `"spearman"`, `"tau_a"`, and `"tau_b"`.
#'   An object is made by [bvd_kappa()], [bvd_rho()], [bvd_spearman()],
#'   [bvd_agreement()], [bvd_custom()], or [bvd_tau()].
#' @param given Optional. A measure, or a list of measures, to hold fixed
#'   besides the margins. The help pages call such a held measure a side
#'   condition.
#' @param at The values at which the measures of `given` are held. With `NULL`
#'   (the default), each measure is held at its value in the table `x`.
#'   Otherwise, `at` has one entry for each measure of `given`. An entry is a
#'   single number for an exact value, `c(lower, upper)` for an interval, or a
#'   value as printed, made by [bvd_printed()]. Either limit of an interval may
#'   be `-Inf` or `Inf`. With several measures, `at` is a list.
#' @param tables Which kind of table to answer for. With `"auto"` (the
#'   default), the function always answers for probability distributions. When
#'   the margins are counts, it also answers for contingency tables, that is,
#'   for tables of counts of the `n` subjects. `"probability"` and `"count"`
#'   give one of the two answers only. For Kendall's tau with a measure held
#'   fixed, the answer for contingency tables is not always offered (see the
#'   section on Kendall's tau).
#' @param tol The numerical tolerance of the checks on every returned table.
#'   For Kendall's tau computed by the branch-and-bound algorithm, it is also
#'   the gap at which an end of the range is settled, in the units of the
#'   measure asked for (see the section on Kendall's tau).
#' @param timeout The time limit in seconds for each integer program. A
#'   search that runs out of time is reported as unresolved, never as a bound.
#'   For Kendall's tau computed by the branch-and-bound algorithm, it is the
#'   time limit for each end, and an end that reaches it has the status
#'   `"time_limit"`, with the two bounds found so far. For Kendall's tau,
#'   `timeout` must be one positive number (`Inf` for no limit).
#' @param node_limit Only for Kendall's tau computed by the branch-and-bound
#'   algorithm: the largest number of nodes for each end, one integer of at
#'   least 1, or `Inf` (default 100000). An end that reaches it has the
#'   status `"node_limit"`, with the two bounds found so far. Only that
#'   algorithm uses the argument.
#'
#' @return An object of class `bvd_bounds`, a list with
#'   * `probability`: the result for probability distributions, a list with
#'     `status` (one for the `lower` and one for the `upper` bound), the two
#'     bounds `lower` and `upper`, and a distribution that attains each
#'     bound, `table_lower` and `table_upper`;
#'   * `count`: the same for contingency tables of the `n` subjects, when the
#'     margins are counts. Its tables hold counts. Where the measure has an
#'     integer statistic, such as the number of agreeing subjects,
#'     `stat_lower` and `stat_upper` give the smallest and the largest value
#'     of that statistic. For a measure that falls as its statistic rises,
#'     such as a weighted kappa with its total distance, the largest value of
#'     the statistic goes with the lower bound. In both parts, `held_lower`
#'     and `held_upper` give the values of the held measures in the two tables
#'     returned;
#'   * `observed`: the value of the measure in the table `x`, if `x` is a
#'     table;
#'   * `frechet`: the values of the measure at the two Frechet tables;
#'   * `conditions`: the side conditions as requested and as imposed. For
#'     contingency tables, the field `imposed_stat` gives the integer values
#'     of the statistic that an interval allows, and `imposed_band` gives the
#'     band used for a measure without an integer statistic (see below). `exact`
#'     says whether the contingency tables admitted were decided in integers
#'     (`NA` when no contingency tables were computed). `held_count` gives
#'     the value of the held measure in the two contingency tables returned;
#'   * `margins`: the margins object, and `label`: the name of the measure.
#'
#'   For Kendall's tau, the result also has `method`, which is `"frechet"`,
#'   `"linear"`, or `"branch_and_bound"` (see the section on Kendall's tau).
#'   Each part has `outer_lower` and `outer_upper`, the outer bounds of the
#'   two ends of the range. A part computed by the branch-and-bound algorithm
#'   also has `search`, a data frame with one row for each end (see the
#'   section on Kendall's tau).
#'
#' @section Probability distributions and contingency tables:
#' The result answers for two kinds of table, in two parts.
#'
#' *Probability distributions.* This part gives the range over all joint
#' distributions with the given margins. It is the answer to use for a
#' population, or for the design of a simulation.
#'
#' *Contingency tables*, printed as "Tables of counts". This part gives the
#' range over all contingency tables with the given margins, that is, what a
#' study of the same `n` subjects with the same margins could have produced.
#' This range lies inside the first one and can be strictly narrower. The
#' one exception is a held measure that is imposed within a band on
#' contingency tables (see the next section), which can admit a table that
#' the exact condition excludes. Both bounds of the range are attained, but
#' the values between them need not all be attained. [bvd_attainable()] lists
#' which values are.
#'
#' @section Measures held fixed on contingency tables:
#' A contingency table can take only certain values of a measure. Therefore,
#' on contingency tables, a side condition is imposed on an integer statistic
#' that determines the held measure, such as the number of agreeing subjects.
#' Such a statistic exists for agreement, for the correlations of integer
#' scores (or of scores that differ by integers), and for a user-defined
#' measure with an integer `g`. It also exists for a kappa with the built-in
#' weights, with integer weights, with weights whose disagreements are
#' integer multiples of one common unit, or with weights stated as fractions,
#' as [bvd_kappa()] describes. The sums of the statistic over the subjects
#' must stay below \eqn{2^{53}}, so that double precision holds them exactly.
#'
#' For a measure with an integer statistic, a side condition can be stated in
#' three ways, and on contingency tables the three are not the same.
#'
#' * *At the observed value* (`at = NULL`). The measure is held at exactly
#'   the value that it has in the table `x`.
#' * *At a stated value* (`at = 0.59`). The measure is held at that number.
#'   However, a rounded number such as 0.59 is usually a value that
#'   no contingency table has. The part for contingency tables is then
#'   `infeasible`. When the number does not correspond to an integer value
#'   of the statistic, a note names the two nearest integer values of the
#'   statistic and the values of the measure that they give.
#' * *In an interval* (`at = c(0.585, 0.595)`). The measure lies between the
#'   two limits, both included. This is the way to enter a value that is
#'   reported after rounding. A value as printed
#'   (`at = bvd_printed("0.59")`) is such an interval: the measure lies
#'   within half a unit of the last printed digit, both limits included.
#'
#' Any other held measure has no integer statistic. On a contingency table,
#' it is then held within `tol` of the request, in the units of the measure,
#' and `conditions` records that band. The answer for probability
#' distributions never uses such a band. Therefore, in a borderline case, the
#' two parts can answer slightly different questions.
#'
#' Each condition records `exact`. It is `TRUE` when the contingency tables
#' admitted were decided in integers without any allowance. This is the case
#' for a measure with an integer statistic held at its value in the table. It
#' is also the case for a printed value of agreement, or of a kappa whose
#' disagreement weights, as stored, are integer multiples of one common unit,
#' or whose weights are stated as fractions (argument `denominator`), as
#' [bvd_kappa()] describes. With both margins fixed, kappa is
#' \eqn{(E - nS)/E}. Here \eqn{S = \sum_{ij} d_{ij} N_{ij}} is the
#' disagreement total of the table \eqn{N}, with integer disagreement
#' weights \eqn{d_{ij}}, and \eqn{E = \sum_{ij} d_{ij} r_i c_j} is computed
#' from the margins of counts \eqn{r} and \eqn{c}. For \eqn{E > 0}, a
#' printed limit \eqn{L/D} is compared as \eqn{D(E - nS) \ge LE}, and for
#' \eqn{E < 0} the inequality is reversed. This comparison needs its
#' cross-products, such as
#' \eqn{E (D - L)} and \eqn{n D}, to stay below \eqn{2^{52}}. The
#' cross-products grow with the digits of the printed value and with the
#' number of subjects. When they do not fit, the printed interval is held as
#' a limit given as a number, and `exact` is `FALSE`, even for weights stated
#' as fractions.
#'
#' `exact` is also `FALSE` when a limit given as a number was converted to
#' the statistic in double precision, with an allowance for roundoff of about
#' \eqn{10^{-14}} in relative terms. It is `FALSE` as well when a measure
#' without an integer statistic was held within the band `tol`. For a
#' condition that is not exact, a returned table can lie just outside the
#' interval requested, by at most that allowance or band. A caller who needs
#' the literal interval compares `held_count` with it.
#'
#' @section One known margin:
#' When only one margin is known, [bvd_margins()] takes it with
#' `free = "column"` (the row margin is known) or `free = "row"` (the column
#' margin is known). The other margin is whatever the table gives. The table
#' is square, with the categories of the known margin. This function then
#' computes the range over all tables with the known margin.
#'
#' The measures offered are exact agreement, a user-defined measure whose
#' `affine` constants do not depend on the margins, and Cohen's kappa or a
#' weighted kappa. Each of them can be the measure to bound or a held one. A
#' kappa needs \eqn{\sum_i p_i (1 - w_{ij}) > 0} for every column \eqn{j},
#' where \eqn{p} is the known margin, so that its chance term is positive on
#' every table. This condition holds for weights with \eqn{w_{ii} = 1} and
#' \eqn{0 \le w_{ij} < 1} off the diagonal when \eqn{p} has at least two
#' positive categories. When the condition fails, the call stops with a
#' message. The correlations are not offered, because the variance of the
#' free margin changes with the table, and so do its midranks for Spearman's
#' correlation.
#'
#' With one margin free, a held kappa becomes two linear conditions. The range
#' of a linear measure is a linear program for probability distributions and
#' an integer program for contingency tables. However, a kappa as the measure
#' to bound is a ratio of two linear functions of the table. For probability
#' distributions, it is solved as one linear program, after a change of
#' variables that divides the table by its chance term. For contingency
#' tables, it is solved by a sequence of integer programs. Starting from a
#' table that meets the conditions, each program looks for a table with a
#' larger (or a smaller) kappa than the best one so far. The sequence stops
#' when a program proves, in integers, that no such table exists.
#'
#' This sequence needs disagreement weights that are integer multiples of one
#' common unit, or weights stated as fractions, as [bvd_kappa()] describes.
#' It also needs counts small enough for every number of the iteration to be
#' exact in double precision. Otherwise, the bounds for contingency tables
#' are unresolved, with a note that says which of the two conditions failed.
#' With weights stated as fractions, numbers that are too large stop the call
#' with a message instead.
#' One `timeout` covers all the programs of one bound. The change of
#' variables is that of Charnes and Cooper (1962) for a ratio of two linear
#' functions, and the sequence of programs is the iteration of Dinkelbach
#' (1967) for a ratio.
#'
#' The result has the fields described under Value. In addition, each
#' returned table has its own totals of the free margin, which `free_lower`
#' and `free_upper` give. The comparison with the Frechet tables is not made
#' (`frechet` is `NULL`), and `observed` is `NULL`, since there is no table.
#'
#' @section Status:
#' Each bound has a status.
#'
#' * `"optimal"`: the bound is attained by the table returned, which has
#'   passed the checks of its margins and of every held measure.
#' * `"infeasible"`: no table has these margins and meets the side
#'   conditions.
#' * `"unresolved"`: the package could not settle the bound, and no bound is
#'   reported. For example, the solver reached the time limit, or a category
#'   is too rare or the scores are too uneven for its arithmetic.
#'
#' The statuses come from computations in double precision, within the
#' tolerances described in this section, and not from exact arithmetic.
#'
#' A side condition that cannot be held in double precision, to the accuracy
#' that the solver needs or to the tolerance of the condition, also leaves
#' the bound `"unresolved"`, with a note. This happens, for example, with a
#' user-defined measure whose `g` has values of very different sizes, or
#' whose values are too large for the tolerance `tol`. The note asks to
#' rescale or recenter `g`. A user-defined measure whose smallest value of
#' `g` and slope are so small that their product leaves the normal range of
#' double precision stops the call with a message.
#'
#' The tests of the package cover two configurations with a rare category: a
#' two by two table whose margins put \eqn{10^{-12}} of the total in one
#' category, for the correlation, and the Frechet tables with a category of
#' \eqn{10^{-11}}. There, the result is either a checked bound or the status
#' `"unresolved"`.
#'
#' A bound that is reported does not depend on the origin or the unit of the
#' scores, or of a user-defined `g`. However, a `g` whose values share a very
#' large offset can leave the bounds `"unresolved"`, as described above.
#'
#' A held measure is imposed within a tolerance that is relative to the size
#' of its value: the table returned is checked to hold it within about `tol`
#' times the larger of one and the absolute value held. The bounds for
#' probability distributions are accurate to about `tol` for the problem
#' stated in that way. Note what this means for a held measure whose changes
#' over the tables are smaller than that tolerance, for example a user-defined
#' measure with a very large constant part and a very small slope. Such a
#' condition hardly restricts the tables, and the bounds can then differ by
#' much more than `tol` from those of the condition taken exactly. Writing the
#' measure without its constant part, or a smaller `tol`, restores the
#' condition.
#'
#' The ends of the range of Kendall's tau computed by the branch-and-bound
#' algorithm have statuses of their own, which the next section describes.
#' The status `"optimal"` is never used for them.
#'
#' @section Kendall's tau:
#' Kendall's tau ([bvd_tau()]) is quadratic in the joint distribution once the
#' margins are given, not linear. Its range is computed in one of three ways,
#' which the field `method` names.
#'
#' * `"frechet"`, when nothing is held. The two ends of the range are the
#'   values of tau at the two Frechet tables (Tchen 1980): the lower table
#'   gives the lower end, and the upper table gives the upper end. For
#'   margins of counts, these are contingency tables, so the ends for
#'   contingency tables and for probability distributions are the same. The
#'   status is `"optimal"`, or `"unresolved"` when a Frechet table does not
#'   pass the checks, which can happen with a very rare category.
#' * `"linear"`, when something is held and one variable has at most two
#'   categories with a positive total. Then, at fixed margins, the numerator
#'   of tau is linear, \eqn{T(P) = 2 \sum_{ij} f_i h_j P_{ij}}, with
#'   \eqn{f_i = \Pr(X < i) - \Pr(X > i)} and
#'   \eqn{h_j = \Pr(Y < j) - \Pr(Y > j)}. The linear programs (for
#'   probability distributions) and the integer programs (for contingency
#'   tables) of the other measures then give the ends, with their statuses.
#' * `"branch_and_bound"`, when something is held and both variables have at
#'   least three categories with a positive total. This method is for
#'   probability distributions only, and the following paragraphs describe
#'   it.
#'
#' The branch-and-bound algorithm is a method of deterministic global
#' optimization (Horst and Tuy 1996). On the changes of a table that keep its
#' margins, the numerator \eqn{T} is written as a linear part plus a sum of
#' squares of coordinates \eqn{y_k}, with weights \eqn{\lambda_k} of both
#' signs. These weights are the eigenvalues of the quadratic form. A node of
#' the search is a box of intervals for the coordinates whose squares make
#' the problem nonconvex. At each node, a linear program replaces each such
#' square by its secant over the interval, and each other square by tangents.
#' These secants and tangents are the convex relaxations of McCormick (1976).
#' The optimal value of the program bounds tau over the node.
#'
#' Each end has an inner and an outer bound. The inner bound is the value of
#' tau at the best table found that passes the checks of the margins and of
#' every held measure in its own units. The search stops when the gap between
#' the two bounds is at most `tol`, in the units of the measure asked for. It
#' also stops at `timeout` seconds or at `node_limit` nodes for the end. For
#' tau-b, the search works in \eqn{T}, with the gap `tol` times
#' \eqn{\sqrt{d_X d_Y}}.
#'
#' With the branch-and-bound algorithm, `lower` and `upper` are the values at
#' the two tables returned, that is, the inner bounds. `outer_lower` and
#' `outer_upper` are the outer bounds. So the lower end lies between
#' `outer_lower` and `lower`, and the upper end lies between `upper` and
#' `outer_upper`. However, these bounds are computed in floating point, and
#' they are not a proof. The solver meets each constraint only to about
#' \eqn{10^{-9}}. Therefore, a table returned can miss a held limit by that
#' much, and a bound can miss the end by a few times as much.
#'
#' The field `search` gives, for each end, its `status`, the `inner` and the
#' `outer` bound, the `gap` between them (in the units of the measure), the
#' largest `violation` of a constraint by the table returned (in the units of
#' the program, see [bvd_tau()]), the number of `nodes`, the `seconds`, and
#' the number of candidate tables `rejected` by the checks. The status of an
#' end is one of the following.
#'
#' * `"gap_met"`: the gap is at most `tol`.
#' * `"time_limit"` or `"node_limit"`: the search stopped at a limit first.
#'   The bounds found so far are reported, or `NA` when there are none.
#' * `"infeasible"`: no distribution meets the side conditions.
#' * `"unresolved"`: a linear program failed, or no table passed the checks.
#'
#' For tau-b, both ends are also `"unresolved"`, with a note and no bounds,
#' when a variable is constant up to the tolerance. This is the case when the
#' probability that two draws of one margin differ is at most
#' \eqn{200 (4\,\mathrm{tol} + 10^{-9})}. Then a distribution within the
#' allowances of the checks can have a tau-b that differs from the end by
#' much more than `tol` (see [bvd_tau()]). This rule also applies to tau-b
#' for probability distributions in the case `"linear"`. It does not apply
#' when nothing is held, where the Frechet tables have the margins without an
#' allowance, nor to contingency tables.
#'
#' With the default `tol = 1e-8`, the gap is about ten times the feasibility
#' tolerance of the solver, which is close to the accuracy that the solver
#' allows. A larger `tol`, such as `1e-6`, settles larger tables faster. It
#' also loosens the checks of the tables returned to the same tolerance.
#'
#' For contingency tables with a side condition, the range of tau is computed
#' only by the integer programs of the case `"linear"`. When both variables
#' have three or more categories, the part for contingency tables is not
#' computed (`count` is `NULL`), and a note says so. With `tables = "count"`,
#' the call stops. Tau cannot be held fixed, and it is not offered with one
#' margin free.
#'
#' @references
#' Charnes, A. and Cooper, W. W. (1962). Programming with linear fractional
#' functionals. *Naval Research Logistics Quarterly*, 9(3-4), 181-186.
#'
#' Cohen, J. (1960). A coefficient of agreement for nominal scales.
#' *Educational and Psychological Measurement*, 20(1), 37-46.
#'
#' Dinkelbach, W. (1967). On nonlinear fractional programming.
#' *Management Science*, 13(7), 492-498.
#'
#' Horst, R. and Tuy, H. (1996). *Global Optimization: Deterministic
#' Approaches*, 3rd edition. Springer.
#'
#' Landis, J. R. and Koch, G. G. (1977). The measurement of observer agreement
#' for categorical data. *Biometrics*, 33(1), 159-174.
#'
#' McCormick, G. P. (1976). Computability of global solutions to factorable
#' nonconvex programs: Part I. Convex underestimating problems.
#' *Mathematical Programming*, 10(1), 147-175.
#'
#' Tchen, A. H. (1980). Inequalities for distributions with given marginals.
#' *The Annals of Probability*, 8(4), 814-827.
#'
#' @examples
#' # Two neurologists classify 149 patients into four diagnostic classes
#' # (Landis and Koch, 1977, Table 1, Winnipeg patients)
#' tab <- ms_diagnosis$winnipeg
#'
#' # What values of kappa do the two margins allow?
#' bvd_bounds(tab, "kappa")
#'
#' # On how many patients could the two have agreed, given the margins and
#' # the observed correlation of their ratings?
#' bvd_bounds(tab, "agreement", given = "rho")
#'
#' # The same when the correlation is known only as "0.59", rounded
#' bvd_bounds(tab, "agreement", given = "rho", at = c(0.585, 0.595))
#'
#' # Kappa printed as 0.208, and only the first neurologist's margin known
#' m <- bvd_margins(c(44, 47, 35, 23), free = "column")
#' bvd_bounds(m, "agreement", given = "kappa", at = bvd_printed("0.208"))
#'
#' # Kendall's tau-b of the Winnipeg table: the margins alone, then with the
#' # correlation held at its value printed to two decimals
#' bvd_bounds(tab, "tau_b")
#' bvd_bounds(tab, "tau_b", given = "rho", at = bvd_printed("0.59"),
#'            tables = "probability", tol = 1e-6)
#' @export
bvd_bounds <- function(x, measure, given = NULL, at = NULL,
                       tables = c("auto", "probability", "count"),
                       tol = 1e-8, timeout = 60, node_limit = 1e5) {
  tables <- match.arg(tables)
  m <- .as_margins(x)
  if (tables == "count" && m$type != "count") {
    stop("`tables = \"count\"` needs margins of counts, but `x` holds probabilities.")
  }
  # Kendall's tau: its own computation (bvd_tau.R), for two given margins only
  if (.is_tau(measure)) {
    if (.free_side(m) != "none") .tau_refuse("free")
    return(.tau_bounds(m, .as_measure(measure), given, at, tables, tol, timeout, node_limit))
  }
  # one margin free: the programs of bvd_free.R
  if (.free_side(m) != "none") return(.free_bounds(m, measure, given, at, tables, tol, timeout))
  b <- .bind(measure, m)
  conds <- .conditions(m, given, at)
  notes <- character(0)

  # ---- probability distributions -------------------------------------------
  prob <- NULL
  if (tables != "count") {
    prob <- .solve_ends(b, m, .rows_probability(conds, m, tol = tol), conds,
                        integer = FALSE, timeout = Inf, tol = tol)
  }
  # ---- count tables ----------------------------------------------------------
  cnt <- NULL; imposed <- NULL
  if (m$type == "count" && tables != "probability") {
    rc <- .rows_count(conds, m, tol = tol)
    notes <- c(notes, rc$notes)
    imposed <- rc$imposed
    if (rc$infeasible) {
      cnt <- .empty_ends("infeasible")
    } else {
      cnt <- .solve_ends(b, m, rc$rows, conds, integer = TRUE, timeout = timeout, tol = tol)
    }
  }
  for (part in list(prob, cnt)) notes <- c(notes, part$message)
  observed <- if (is.null(m$observed)) NULL else if (m$type == "count") {
    .value_count(b, m$observed, sum(m$observed))
  } else .value(b, m$observed / sum(m$observed))
  out <- list(label = b$label, stat_label = b$stat_label, has_stat = !is.null(b$S),
              probability = prob, count = cnt, observed = observed,
              observed_stat = if (!is.null(m$observed) && m$type == "count" && !is.null(b$S)) {
                .stat_shown(b, m, round(sum(b$S * m$observed)))
              } else NULL,
              frechet = .frechet_report(b, m, conds, if (!is.null(prob)) prob else cnt, tol),
              conditions = .held_at_count(.describe_conditions(conds, m, imposed), cnt),
              notes = unique(notes), margins = m)
  class(out) <- "bvd_bounds"
  out
}

#' @rdname bvd_bounds
#' @param digits Number of significant digits to print.
#' @param ... Not used.
#' @export
print.bvd_bounds <- function(x, digits = 4, ...) {
  m <- x$margins
  n <- m$n
  cat("Bounds of ", x$label, "\n", sep = "")
  free <- .free_side(m)
  if (free == "none") {
    cat("Held fixed: the row and column totals (", .type_text(m), ")\n", sep = "")
  } else {
    cat("Held fixed: the ", if (free == "column") "row" else "column", " totals (", .type_text(m),
        "); the ", free, " totals are free\n", sep = "")
  }
  for (cd in x$conditions) cat(strwrap(cd$text, indent = 12, exdent = 14), sep = "\n")
  if (!is.null(x$observed)) {
    cat("In the table given: ", .fmt(x$observed, digits), sep = "")
    if (!is.null(x$observed_stat)) cat(" (", x$stat_label, ": ", format(x$observed_stat), ")", sep = "")
    cat("\n")
  }
  show <- function(part, head, count) {
    # an end of Kendall's tau computed by the branch and bound (bvd_tau.R)
    if (!is.null(part$search)) return(.tau_show(part, head, digits))
    st <- part$status
    if (all(st == "optimal")) {
      cat(head, .fmt(part$lower, digits), " to ", .fmt(part$upper, digits), "\n", sep = "")
      if (count && !is.null(part$stat_lower)) {
        cat("    ", x$stat_label, ": ", format(part$stat_lower), " to ",
            format(part$stat_upper), "\n", sep = "")
      }
      if (count && isTRUE(x$has_stat)) {
        cat("    both ends are attained by a table; bvd_attainable() lists the values in between\n")
      } else if (count) {
        cat("    both ends are attained by a table; not every value in between need be\n")
      } else if (!is.null(part$stat_lower) && m$type == "count") {
        cat("    average ", x$stat_label, " in samples of ", format(n), ": ",
            format(round(part$stat_lower, 2)), " to ", format(round(part$stat_upper, 2)), "\n", sep = "")
      }
      if (free != "none" && !is.null(part$free_lower)) {
        tot <- function(v) paste(if (count) format(v, trim = TRUE) else .fmt(v, digits), collapse = ", ")
        cat("    ", free, " totals of the two tables: ", tot(part$free_lower), " (lower end); ",
            tot(part$free_upper), " (upper end)\n", sep = "")
      }
    } else if (all(st == "infeasible")) {
      cat(head, "none: no such ", if (count) "table of counts" else "distribution",
          " has what is held fixed\n", sep = "")
    } else {
      cat(head, "lower end ", if (st[["lower"]] == "optimal") .fmt(part$lower, digits) else st[["lower"]],
          ", upper end ", if (st[["upper"]] == "optimal") .fmt(part$upper, digits) else st[["upper"]],
          "\n", sep = "")
    }
  }
  if (!is.null(x$count)) {
    show(x$count, sprintf("Tables of counts (%s subjects): ", format(n)), TRUE)
  }
  if (!is.null(x$probability)) show(x$probability, "Probability distributions:      ", FALSE)
  f <- x$frechet
  if (!is.null(f)) {
    says <- c(lower = "attains the lower end", upper = "attains the upper end",
              both = "attains both ends", neither = "attains neither end")
    tail <- if (anyNA(f$attains)) {
      NULL
    } else if (length(x$conditions) && !any(f$satisfies_conditions)) {
      "neither has what is held fixed"
    } else if (identical(f$attains, c("lower", "upper"))) {
      "they attain the lower and the upper end"
    } else if (all(f$attains == "neither")) {
      "neither attains an end"
    } else {
      sprintf("the first %s, the second %s", says[[f$attains[1L]]], says[[f$attains[2L]]])
    }
    cat(strwrap(paste0(sprintf(paste0("The two Frechet tables (the most discordant and the most ",
                                      "concordant with these totals) give %s and %s"),
                               .fmt(f$value[1L], digits), .fmt(f$value[2L], digits)),
                       if (is.null(tail)) "." else paste0("; ", tail, ".")), exdent = 4),
        sep = "\n")
  }
  for (nt in x$notes) cat(strwrap(paste("Note:", nt), exdent = 2), sep = "\n")
  invisible(x)
}

#################### INTERNAL HELPER FUNCTIONS ####################

# Solve the minimum and the maximum of the measure's kernel sum, and return
# the two ends ordered by the value of the coefficient (a negative slope
# exchanges them). The values are recomputed from the checked tables, and each
# table is checked once more, by the held coefficients themselves, to have
# what was requested.
.solve_ends <- function(b, m, rows, conds, integer, timeout, tol) {
  tot <- .mass(m)
  use_S <- integer && !is.null(b$S)             # whole-number objective for count tables
  # (.objective_kernel() of bvd_measures.R: a user-defined kernel as given,
  # when its shift by its smallest value rounded)
  obj <- as.vector(if (use_S) b$S else .objective_kernel(b))
  exact <- integer && all(vapply(conds, function(cd) !is.null(cd$b$S), logical(1)))
  slack <- if (exact) 1e-9 else 4 * tol
  ends <- lapply(c("min", "max"), function(dirn) {
    s <- .bvd_solve(dirn, obj, m, rows = rows, integer = integer, timeout = timeout, tol = tol)
    e <- list(status = s$status, value = NA_real_, t = NULL, table = NULL, held = NULL,
              residual = s$residual, message = s$message)
    if (s$status == "optimal") {
      P <- s$table / tot
      if (!.held_ok(conds, P, slack, N = if (integer) s$table else NULL)) {
        e$status <- "unresolved"
        e$message <- "the table found does not have the value requested for a held coefficient"
        return(e)
      }
      # for a count table from the counts, so that a kappa with whole-number
      # weights is computed in whole numbers (.value_count() of bvd_measures.R)
      e$value <- if (integer) .value_count(b, s$table, tot) else .value(b, P)
      # the statistic in mass units: a whole number for a count table, an
      # expected count for a distribution
      if (!is.null(b$S)) e$t <- if (integer) round(sum(b$S * s$table)) else sum(b$S * s$table)
      e$table <- .with_names(if (integer) s$table else P, m)
      e$held <- .held_values(conds, P, N = if (integer) s$table else NULL)
    }
    e
  })
  # The minimum of the objective is the lower end unless the slope is negative.
  slope <- if (use_S) b$SB else b$B
  ord <- if (slope < 0) c(2L, 1L) else c(1L, 2L)
  lo <- ends[[ord[1L]]]; hi <- ends[[ord[2L]]]
  # the statistic as displayed (count margins only)
  shown <- function(t) if (is.null(t) || m$type != "count") NULL else .stat_shown(b, m, t)
  st <- c(shown(lo$t), shown(hi$t))
  res <- c(lo$residual, hi$residual); res <- res[!is.na(res)]
  list(status = c(lower = lo$status, upper = hi$status),
       lower = lo$value, upper = hi$value,
       table_lower = lo$table, table_upper = hi$table,
       stat_lower = if (length(st) == 2L) min(st) else NULL,
       stat_upper = if (length(st) == 2L) max(st) else NULL,
       t_lower = lo$t, t_upper = hi$t,
       held_lower = lo$held, held_upper = hi$held,
       residual = if (length(res)) max(res) else NA_real_,
       message = unique(c(lo$message, hi$message)))
}

# A result with no table, used when the side conditions rule out every table
# before a program is solved.
.empty_ends <- function(status) {
  list(status = c(lower = status, upper = status), lower = NA_real_, upper = NA_real_,
       table_lower = NULL, table_upper = NULL, stat_lower = NULL, stat_upper = NULL,
       t_lower = NULL, t_upper = NULL, held_lower = NULL, held_upper = NULL,
       residual = NA_real_, message = NULL)
}

# The side conditions as requested and as imposed: kind, limits in coefficient
# units, for count tables the limits of the whole-number statistic (or the band
# of a real-valued kernel), and a line of text for printing.
.describe_conditions <- function(conds, m, imposed = NULL) {
  lapply(seq_along(conds), function(j) {
    cd <- conds[[j]]; b <- cd$b
    imp <- if (length(imposed) >= j) imposed[[j]] else NULL
    stat <- if (cd$kind == "observed" && !is.null(cd$N) && !is.null(b$S)) {
      .stat_shown(b, m, round(sum(b$S * cd$N)))
    } else NULL
    text <- switch(cd$kind,
      observed = sprintf("%s = %s, its value in the table given%s", b$label,
                         format(cd$lower, digits = 6),
                         if (!is.null(stat)) sprintf(" (%s: %s)", b$stat_label, format(stat)) else ""),
      value = sprintf("%s = %s, a stated value", b$label, format(cd$lower, digits = 10)),
      interval = sprintf("%s between %s and %s%s%s", b$label, format(cd$lower, digits = 10),
                         format(cd$upper, digits = 10),
                         if (!is.null(cd$printed)) sprintf(", printed as \"%s\"", cd$printed$text) else "",
                         if (!is.null(imp$stat)) {
                           sprintf(" (for tables of counts, %s from %s to %s)", b$stat_label,
                                   format(imp$stat[1L]), format(imp$stat[2L]))
                         } else ""))
    if (!is.null(imp$band)) {
      # the half-width of the band, read off a finite limit (an interval may be one-sided)
      half <- if (is.finite(cd$lower)) cd$lower - imp$band[1L] else imp$band[2L] - cd$upper
      text <- paste0(text, sprintf("; for tables of counts held within %s of the request",
                                   format(half, digits = 2)))
    }
    if (b$short == "rho") {
      text <- paste0(text, sprintf("; scores %s", paste(format(m$scores_x), collapse = ", ")),
                     if (!identical(m$scores_x, m$scores_y)) {
                       sprintf(" (rows) and %s (columns)", paste(format(m$scores_y), collapse = ", "))
                     } else "")
    }
    list(label = b$label, kind = cd$kind, lower = cd$lower, upper = cd$upper,
         stat_label = b$stat_label, stat = stat, imposed_stat = imp$stat,
         imposed_band = imp$band, text = text,
         printed = if (!is.null(cd$printed)) cd$printed$text else NULL,
         exact = if (is.null(imp$exact)) NA else imp$exact)
  })
}

# Add to each described condition the value of its held coefficient in the
# two count tables returned (NA at an end without a table). `cnt` is the count
# part of a result, or NULL.
.held_at_count <- function(described, cnt) {
  if (is.null(cnt)) return(described)
  lapply(seq_along(described), function(j) {
    pick <- function(h) if (is.null(h) || length(h) < j) NA_real_ else unname(h[j])
    described[[j]]$held_count <- c(lower = pick(cnt$held_lower), upper = pick(cnt$held_upper))
    described[[j]]
  })
}

# Values of the coefficient at the two Frechet tables, whether each satisfies
# the side conditions, and which end of the range `ref` (the probability part,
# or the count part when only that was computed) each attains. `attains` is NA
# when the range was not settled.
.frechet_report <- function(b, m, conds, ref, tol) {
  fr <- .frechet_upper(m$px, m$py)
  k <- length(m$py)
  fl <- .frechet_upper(m$px, rev(m$py))[, rev(seq_len(k)), drop = FALSE]
  tabs <- list(lower = fl, upper = fr)
  vals <- vapply(tabs, function(P) .value(b, P), numeric(1))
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
             satisfies_conditions = unname(ok), attains = attains,
             stringsAsFactors = FALSE)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# Number formatting for the print methods (no padding, also for vectors).
.fmt <- function(v, digits = 4) trimws(formatC(v, digits = digits, format = "g", flag = ""))
