# ==============================================================================
# File: bvd_measures.R
# Purpose: The coefficients ("measures") of the package. With the two margins
#   fixed, each is affine in the joint probabilities:
#       m(P) = A + B * sum_ij G_ij P_ij,
#   where the kernel G and the constants A and B depend on the margins and the
#   scores but not on P. Where a measure has one, the file also records a
#   whole-number statistic S with  m(N / n) = SA + SB * sum_ij S_ij N_ij / n,
#   used to impose conditions on count tables without a tolerance.
#
# EXPORTED FUNCTIONS:
#   - bvd_agreement()       Proportion of exact agreement, P(X = Y)
#   - bvd_kappa()           Cohen's kappa, unweighted or weighted
#   - bvd_rho()             Pearson correlation of the scores
#   - bvd_spearman()        Spearman's correlation: Pearson's of the midranks
#   - bvd_custom()          A user-defined coefficient
#   - bvd_value()           The value of a coefficient on a table
#   - print.bvd_measure()   Print a measure
#
# INTERNAL HELPERS:
#   - .as_measure()         Resolve a short name or check an object
#   - .bind()               Bind a measure to margins: G, A, B, S, SA, SB, d0, d1
#   - .bind_correlation()   The part of .bind() shared by the two correlations
#   - .midranks()           The midranks of one margin (doubled for counts)
#   - .stat_shown()         The whole-number statistic as displayed
#   - .standardize()        Standardized scores, stable for any origin and unit
#   - .value()              A + B * sum(G * P) for a table of proportions
#   - .value_count()        The coefficient at a table of counts
#   - .value_stat()         The coefficient at values of the whole-number statistic
#   - .kappa_from_total()   Kappa from the whole-number total of a table
#   - .value_error(), .check_value()  The loss of a user-defined kernel at binding
#   - .dot_affine()         alpha + beta sum(G W) / n with the rounding errors carried along
#   - .objective_kernel()   The kernel of a measure as the objective of a program
#   - .require_square()     Agreement measures need matching categories
#   - .kappa_weights()      The disagreement weights of kappa
#   - .exact_scale()        An exact common scale of the disagreement weights
#   - .pow2_unit()          The largest power of two dividing a double
#   - .check_fraction_weights() Check numerators and a denominator
#   - .fraction_dis()       Whole-number disagreement weights of stated fractions
#   - .fraction_too_large() Stop for stated fractions too large for exact sums
#   - .kappa_exact_chance() The chance total of a kappa in whole numbers
#   - .kappa_exact_table()  The whole numbers of a kappa at a table of counts
#   - .kappa_cancellation_guard() Stop when a chance disagreement of both signs cancels
#   - .check_kernel_range() Stop for a custom kernel outside the normal range

#################### EXPORTED MAIN FUNCTIONS ####################

#' Measures of agreement and association
#'
#' These functions create the dependence measures of the package: exact
#' agreement, Cohen's kappa and weighted kappa, the Pearson correlation,
#' Spearman's correlation, and a measure defined by the user. The other
#' functions of the package compute these measures, bound them, or hold them
#' fixed. Most calls do not need the functions themselves, because the
#' built-in measures can also be named by a short string: `"agreement"`,
#' `"kappa"`, `"kappa_linear"`, `"kappa_quadratic"`, `"rho"`, and
#' `"spearman"`. Kendall's tau is not of the linear form below. It has its own
#' help page, [bvd_tau()], and the short names `"tau_a"` and `"tau_b"`.
#'
#' @details
#' Let \eqn{P_{ij}} denote the proportion of subjects that the first variable
#' puts in category \eqn{i} and the second variable puts in category \eqn{j},
#' and let \eqn{p_i} and \eqn{q_j} denote the two margins.
#'
#' * `bvd_agreement()` is the proportion of exact agreement,
#'   \eqn{\sum_i P_{ii}}.
#' * `bvd_kappa()` is Cohen's kappa, \eqn{(p_o - p_e) / (1 - p_e)}. Here
#'   \eqn{p_o = \sum_{ij} w_{ij} P_{ij}} is the observed weighted agreement,
#'   and \eqn{p_e = \sum_{ij} w_{ij} p_i q_j} is the expected one. Unweighted
#'   kappa has \eqn{w_{ij} = 1} for \eqn{i = j} and 0 otherwise. For \eqn{k}
#'   categories, linear weights are \eqn{w_{ij} = 1 - |i - j| / (k - 1)}, and
#'   quadratic weights are \eqn{w_{ij} = 1 - (i - j)^2 / (k - 1)^2}.
#' * `bvd_rho()` is the Pearson correlation of the category scores.
#' * `bvd_spearman()` is Spearman's correlation, that is, the Pearson
#'   correlation of the midranks, which the two margins fix. For a margin of
#'   counts \eqn{r}, the midrank of category \eqn{i} is
#'   \eqn{R_i = \sum_{a < i} r_a + (r_i + 1)/2}. This is the average rank of
#'   the subjects in category \eqn{i} when all subjects are ranked with ties.
#'   For a probability margin, the midrank is \eqn{F(i - 1) + p_i / 2}, where
#'   \eqn{F} is the distribution function. A common constant and a common
#'   factor of the midranks do not change the correlation. The scores of the
#'   margins are not used.
#' * `bvd_custom()` is \eqn{\alpha + \beta \sum_{ij} g(x_i, y_j) P_{ij}} for a
#'   function \eqn{g}, the kernel, of the score \eqn{x_i} of the first
#'   variable and the score \eqn{y_j} of the second.
#'
#' Once the margins are given, each of these measures is linear in the joint
#' distribution, that is, a constant plus a linear function of the cells
#' \eqn{P_{ij}}. This is what lets the package compute exact bounds by linear
#' programming.
#'
#' **Measures of agreement use positions, not scores.** In `bvd_agreement()`
#' and `bvd_kappa()`, \eqn{i} and \eqn{j} are the positions of the categories.
#' That is, the first row category is matched with the first column category,
#' and so on. The table must be square. If both dimensions have names, the
#' names must be the same and in the same order.
#'
#' **A measure defined by the user.** When the kernel `g` takes integer
#' values, the measure has an integer statistic, the sum of `g` over the
#' subjects. A condition on such a measure is then imposed on contingency
#' tables (tables of counts) through that statistic, without the band `tol`.
#' A limit given as a number is still converted to the statistic in double
#' precision, with the allowance for roundoff that [bvd_bounds()] describes.
#' The statistic requires the largest value of `g`, counted from its smallest
#' value, to stay below \eqn{2^{52}}, and its product with the number of
#' subjects to stay below \eqn{2^{53}}. Beyond that, a held measure is kept
#' within the band `tol` instead.
#'
#' Double precision also limits the sizes of `g` and \eqn{\beta}. A call that
#' uses the measure on given margins stops with a message when they are so
#' small or so large that their product, or their products with the
#' probabilities, leave the normal range of double precision. The message
#' asks to rescale the kernel and its affine constants together. When the
#' measure is held fixed and the entries of `g` are of such different sizes
#' that double precision cannot hold the condition to the accuracy of the
#' solver or to `tol`, the bounds get the status `"unresolved"`. A note then
#' asks to rescale or recenter the kernel.
#'
#' The values of the measure, and its range when it is the measure to bound,
#' are computed from `g` and \eqn{\alpha} as given, with the rounding errors
#' of the sums carried along. Therefore, a large common part of `g` that
#' \eqn{\alpha} cancels does not cost digits there. For such a measure,
#' [bvd_region()] stops with a message when the kernel, counted from its
#' smallest value, has lost more than \eqn{10^{-9}} of the value.
#'
#' @param weights For `bvd_kappa()`: `"unweighted"` (the default), `"linear"`,
#'   `"quadratic"`, or a square matrix of agreement weights with one row and
#'   one column per category and 1 for full agreement. The weights are used
#'   exactly as stored. That is, a weight near a fraction is never replaced by
#'   the fraction.
#'
#'   When a kappa with a matrix of weights is held fixed on a contingency
#'   table, it is compared in integers in two cases. The first case is a
#'   matrix of integer weights. The second case is a matrix whose
#'   disagreement weights \eqn{1 - w_{ij}}, as stored, are computed without
#'   rounding and are one positive number times integers of at most
#'   \eqn{2^{20}}. This holds for fractions with a power of two as
#'   denominator, such as 1, 1/2, 1/4, and 0. A common factor of the
#'   disagreement weights cancels in kappa. However, a weight
#'   that double precision stores only approximately, such as 1/3 or 0.1, is
#'   held within a band instead, and the condition then records
#'   `exact = FALSE`. To have such weights compared exactly, state them as
#'   fractions with `denominator`. With `denominator`, `weights` is the matrix
#'   of the integer numerators.
#'
#'   Weights above 1 next to weights below 1 give disagreement weights of
#'   both signs, and then the
#'   chance disagreement can cancel. The call stops with a message when the
#'   chance disagreement cannot be computed in integers (see [bvd_value()])
#'   and its rounding error in double precision is not below \eqn{10^{-10}}
#'   of it.
#' @param denominator For `bvd_kappa()`: `NULL` (the default), or one positive
#'   integer. The agreement weights are then exactly `weights / denominator`,
#'   where `weights` is a square matrix of integer numerators. For example,
#'   `matrix(c(3, 1, 0, 1, 3, 1, 0, 1, 3), 3)` over 3 gives the weights 1,
#'   1/3, and 0. Such a kappa is compared in integers on contingency tables.
#'   The comparison uses the numerators of the disagreement weights,
#'   `denominator - weights`, which are divided, together with the
#'   denominator, by their common factor. Three size checks decide how the
#'   comparison is made.
#'
#'   (1) These reduced integers may be at most \eqn{2^{20}}. Otherwise,
#'   `bvd_kappa()` stops.
#'
#'   (2) Their totals over the subjects must stay below \eqn{2^{53}}, or below
#'   \eqn{2^{52}} with one margin free. Otherwise, the call that uses the
#'   kappa with these margins stops with a message, instead of holding the
#'   kappa within a band.
#'
#'   (3) A printed value ([bvd_printed()]) held on contingency tables is
#'   compared in integers only when its cross-products with the chance total
#'   of the margins stay below \eqn{2^{52}}. These cross-products grow with
#'   the number of printed digits and with the number of subjects. Otherwise,
#'   the printed interval is held within a band. With both margins fixed, its
#'   limits are converted to the integer statistic in double precision, with
#'   an allowance for roundoff. With one margin free, its limits are widened
#'   by `tol`, so a table returned can lie just outside the printed interval.
#'
#'   The field `exact` of each condition of a result of [bvd_bounds()] says
#'   which case occurred: `TRUE` for a comparison in integers, and `FALSE` for
#'   a band.
#' @param g For `bvd_custom()`: the kernel \eqn{g} of the formula above. It is
#'   either an R function of two arguments, the score of the first variable
#'   and the score of the second, that works on vectors, or a matrix with one
#'   row per category of the first variable and one column per category of
#'   the second.
#' @param affine For `bvd_custom()`: `NULL` for the plain expectation of `g`,
#'   `c(alpha, beta)` with `beta` not zero, or a function of a
#'   [bvd_margins()] object that returns `c(alpha, beta)`.
#' @param label A short name for printed results.
#' @param square For `bvd_custom()`: `TRUE` if the measure needs a square
#'   table with matching categories.
#'
#' @return An object of class `bvd_measure`.
#'
#' @examples
#' bvd_kappa()
#' bvd_kappa("quadratic")
#'
#' # Weights 1, 1/3 and 0, stated as exact fractions: numerators over 3
#' w3 <- bvd_kappa(matrix(c(3, 1, 0, 1, 3, 1, 0, 1, 3), 3), denominator = 3)
#' tab3 <- matrix(c(20, 5, 1, 4, 15, 6, 2, 3, 24), 3)
#' bvd_value(tab3, w3)
#'
#' # The probability that two ratings differ by at most one category
#' near <- bvd_custom(function(x, y) abs(x - y) <= 1, label = "within one category")
#' tab <- ms_diagnosis$winnipeg
#' bvd_value(tab, near)
#' @name bvd_measures
NULL

#' @rdname bvd_measures
#' @export
bvd_agreement <- function() {
  structure(list(kind = "agreement", label = "exact agreement, P(X = Y)",
                 short = "agreement", square = TRUE),
            class = "bvd_measure")
}

#' @rdname bvd_measures
#' @export
bvd_kappa <- function(weights = "unweighted", denominator = NULL) {
  if (!is.null(denominator)) {
    # weights stated as fractions: whole-number numerators over one denominator
    if (is.character(weights)) {
      stop("`denominator` is for a matrix of whole-number numerators; leave it NULL with `weights = \"",
           paste(weights, collapse = ", "), "\"`.")
    }
    .check_fraction_weights(weights, denominator)
    .fraction_dis(weights, denominator)                 # stops when the reduced numbers are too large
    return(structure(list(kind = "kappa", weights = weights, denominator = as.numeric(denominator),
                          label = "weighted kappa, user weights", short = "kappa_weights",
                          square = TRUE),
                     class = "bvd_measure"))
  }
  if (is.character(weights)) {
    if (length(weights) != 1L || !weights %in% c("unweighted", "linear", "quadratic")) {
      stop("`weights` must be \"unweighted\", \"linear\", \"quadratic\" or a square matrix.")
    }
    label <- switch(weights, unweighted = "Cohen's kappa",
                    linear = "weighted kappa, linear weights",
                    quadratic = "weighted kappa, quadratic weights")
    short <- switch(weights, unweighted = "kappa", linear = "kappa_linear",
                    quadratic = "kappa_quadratic")
  } else {
    if (!is.matrix(weights) || !is.numeric(weights) || nrow(weights) != ncol(weights) ||
        any(!is.finite(weights))) {
      stop("A weight matrix must be a square numeric matrix without missing entries.")
    }
    label <- "weighted kappa, user weights"; short <- "kappa_weights"
  }
  structure(list(kind = "kappa", weights = weights, label = label, short = short,
                 square = TRUE),
            class = "bvd_measure")
}

#' @rdname bvd_measures
#' @export
bvd_rho <- function() {
  structure(list(kind = "rho", label = "Pearson correlation of the scores, rho",
                 short = "rho", square = FALSE),
            class = "bvd_measure")
}

#' @rdname bvd_measures
#' @export
bvd_spearman <- function() {
  structure(list(kind = "spearman", label = "Spearman's correlation, the correlation of the midranks",
                 short = "spearman", square = FALSE),
            class = "bvd_measure")
}

#' @rdname bvd_measures
#' @export
bvd_custom <- function(g, affine = NULL, label = "custom coefficient", square = FALSE) {
  if (!is.function(g) && !(is.matrix(g) && (is.numeric(g) || is.logical(g)))) {
    stop("`g` must be a function of two scores or a numeric matrix on the grid of categories.")
  }
  if (!is.null(affine) && !is.function(affine)) {
    if (!is.numeric(affine) || length(affine) != 2L || any(!is.finite(affine)) || affine[2L] == 0) {
      stop("`affine` must be NULL, c(alpha, beta) with beta not zero, or a function of the margins.")
    }
  }
  if (!is.character(label) || length(label) != 1L) stop("`label` must be one character string.")
  structure(list(kind = "custom", g = g, affine = affine, label = label, short = "custom",
                 square = isTRUE(square)),
            class = "bvd_measure")
}

#' @rdname bvd_measures
#' @param x For `print()`, a measure.
#' @param ... Not used.
#' @export
print.bvd_measure <- function(x, ...) {
  cat("Coefficient: ", x$label, "\n", sep = "")
  invisible(x)
}

#' The value of a measure on a table
#'
#' Computes the value of a dependence measure of agreement or association on
#' a two-way table. The table can be a contingency table, that is, a table of
#' counts, or a table of probabilities.
#'
#' @param x A two-way table (a numeric matrix or a `table`), or the result of
#'   [bvd_margins()] called on a table.
#' @param measure The measure, given by a short name or by an object. The
#'   short names are `"agreement"`, `"kappa"`, `"kappa_linear"`,
#'   `"kappa_quadratic"`, `"rho"`, `"spearman"`, `"tau_a"`, and `"tau_b"`.
#'   An object is made by [bvd_kappa()], [bvd_rho()], [bvd_spearman()],
#'   [bvd_agreement()], [bvd_custom()], or [bvd_tau()].
#'
#' @return A single number.
#'
#' @details
#' The formulas are in [bvd_measures] and, for Kendall's tau, in [bvd_tau()].
#' Kappa is not defined when the expected agreement is one. The two
#' correlations and tau-b are not defined when all subjects of one variable
#' fall in a single category. In these cases, the function stops with an
#' error. For a contingency table, Kendall's tau-a is computed with the two
#' subjects drawn with replacement, as [bvd_tau()] explains.
#'
#' Kappa on a contingency table is computed from integers when its
#' disagreement weights are integers, one positive number times integers, or
#' stated as fractions ([bvd_kappa()]). The value is then \eqn{(E - nS)/E},
#' where \eqn{S} is the total disagreement over the subjects and \eqn{E} is
#' computed in the same way from the margins of the table, and the only
#' rounding is the final division. This requires the sums of the absolute
#' terms of \eqn{E} and of \eqn{nS}, and their total, to stay below
#' \eqn{2^{53}} after the table is divided by the greatest common divisor of
#' its counts. In this computation, kappa is undefined precisely when
#' \eqn{E = 0}. When these sums do not fit, the positive and the negative
#' terms of \eqn{S} are added separately, and kappa still comes from integers
#' when the two subtotals stay below \eqn{2^{53}}. Otherwise, and for a table
#' of probabilities, kappa is computed in double precision. Note that the
#' disagreement weights can have both signs, when some weights are above 1
#' and others below. If the chance disagreement of such a kappa cancels in
#' double precision, or if the value for a very large table of counts cannot
#' be computed to \eqn{10^{-9}} of it, the function stops with a message
#' ([bvd_kappa()]).
#'
#' For a user-defined measure, the value is computed from `g` and
#' \eqn{\alpha} as given, with the rounding errors of the sum carried along
#' ([bvd_custom()]). The function stops with a message when the
#' kernel or the slope is so small or so large that their products with the
#' probabilities leave the normal range of double precision. The message asks
#' for a rescaled kernel.
#'
#' @examples
#' tab <- ms_diagnosis$winnipeg
#' bvd_value(tab, "kappa")
#' bvd_value(tab, "rho")
#' bvd_value(tab, "spearman")
#' bvd_value(tab, "tau_b")
#' @export
bvd_value <- function(x, measure) {
  m <- .as_margins(x)
  if (is.null(m$observed)) stop("`x` must be a table: two margins alone do not determine the value.")
  # Kendall's tau is a quadratic form of the table, computed directly (bvd_tau.R)
  if (.is_tau(measure)) return(.tau_value(.as_measure(measure), m$observed / sum(m$observed), m$px, m$py))
  b <- .bind(measure, m)
  # a kappa of a table of counts with whole-number disagreement weights: from
  # whole numbers, (E - n S) / E, with one final division, when they fit
  if (m$type == "count" && !is.null(b$kappa_Dn)) {
    ex <- .kappa_exact_table(b$kappa_Dn, m$observed)
    if (!is.null(ex)) {
      if (ex$E == 0) stop("Kappa is not defined for these margins: the expected agreement is exactly one.")
      return((ex$E - ex$n * ex$S) / ex$E)
    }
  }
  if (m$type == "count") return(.value_count(b, m$observed, sum(m$observed)))
  .value(b, m$observed / sum(m$observed))
}

#################### INTERNAL HELPER FUNCTIONS ####################

# Resolve a short name, or check that an object is a measure.
.as_measure <- function(measure) {
  if (inherits(measure, "bvd_measure")) return(measure)
  if (is.character(measure) && length(measure) == 1L) {
    return(switch(measure,
                  agreement = bvd_agreement(),
                  kappa = bvd_kappa(),
                  kappa_linear = bvd_kappa("linear"),
                  kappa_quadratic = bvd_kappa("quadratic"),
                  rho = bvd_rho(),
                  spearman = bvd_spearman(),
                  tau_a = bvd_tau("a"),
                  tau_b = bvd_tau("b"),
                  stop(sprintf(paste0("Unknown coefficient \"%s\". Use \"agreement\", \"kappa\", ",
                                      "\"kappa_linear\", \"kappa_quadratic\", \"rho\", \"spearman\", ",
                                      "\"tau_a\", \"tau_b\", or an object from bvd_custom()."), measure))))
  }
  stop("A coefficient must be a short name such as \"kappa\" or an object such as bvd_kappa().")
}

# Bind a measure to margins. Returns
#   G, A, B     the coefficient is A + B * sum(G * P) for proportions P. G is
#               kept at a moderate size and near zero, so that this sum does
#               not lose digits: kappa is written through its disagreement
#               weights, the correlation through standardized scores, and a
#               custom kernel is shifted by its smallest value.
#   S, SA, SB   where there is one, a whole-number statistic: the coefficient
#               of a count table N of n subjects is SA + SB * sum(S * N) / n.
#               S is reduced (it starts at zero), so that conditions on count
#               tables are exact and do not depend on the origin of the scores.
#   d0, d1      the statistic as displayed is n * d0 + d1 * sum(S * N); for
#               example the number of agreeing subjects is n minus the number
#               of disagreeing ones, which is the reduced statistic of kappa.
#   d0_count    for count margins and the correlations, the offset n * d0 as a
#               whole number computed from the count margins (n * d0 in double
#               precision need not be whole); .stat_shown() uses it.
#   G_raw       for a custom measure, its kernel as given (see the end)
#   whole_form  for agreement and for a kappa with whole-number disagreement
#               weights, what a comparison in whole numbers needs (used for
#               printed values on count tables, .printed_stat_limits()):
#               kind "share" (the coefficient is sum(S * N) / n), or kind
#               "kappa" with the whole-number disagreement weights Dn = den * D
#               and the offset alpha, Dn = alpha + S elementwise.
#   stat_label  the name of the displayed statistic
#   A_exact     for a custom measure, whether A = alpha + beta c0 was computed
#               without rounding (the other measures have an exact A, 0 or 1),
#               and A_err a bound on its error
#   G_err       a bound on the rounding error of each entry of G against the
#               kernel as the user stated it: 0 for a kernel computed without
#               rounding (agreement; a custom kernel whose shift by c0 did not
#               round; a kappa whose disagreement weights are exact as
#               stored), positive for one computed with rounding (the
#               standardized scores of the correlations; Dn / den or
#               d / (k - 1) that rounded; a shift that rounded). The held rows
#               carry it (`err`), so that .prepare_row() of bvd_solver.R keeps
#               an entry regardless of size only when it is exactly the
#               mathematical one.
#   B_rel       for a kappa, a bound on the relative error of the slope B
#   kappa_Dn    for a kappa of count margins whose chance total is exact, the
#               whole-number disagreement weights, for bvd_value()
# `range_check = FALSE` skips .check_kernel_range() for a caller that reads the
# kernel as given and never forms its products with probabilities
# (bvd_superadditive()).
.bind <- function(measure, m, range_check = TRUE) {
  ms <- .as_measure(measure)
  if (ms$kind == "tau") .tau_refuse("bind")              # not linear in the table
  r <- length(m$px); k <- length(m$py)
  if (ms$square) .require_square(m, ms$label)
  ind <- outer(m$px, m$py)                              # the independence table
  out <- list(label = ms$label, short = ms$short, G = NULL, A = 0, B = 1,
              S = NULL, SA = NA_real_, SB = NA_real_, d0 = 0, d1 = 1, stat_label = NULL)
  if (ms$kind == "agreement") {
    out$G <- diag(r); out$G_err <- 0 * out$G          # the kernel as stated, exactly
    out$S <- diag(r); out$SA <- 0; out$SB <- 1
    out$stat_label <- "number of agreeing subjects"
    out$whole_form <- list(kind = "share")
  } else if (ms$kind == "kappa") {
    w <- .kappa_weights(ms$weights, r, ms$denominator)
    de <- sum(w$D * ind)                                 # expected disagreement, 1 - p_e
    # Count margins with whole-number disagreement weights Dn (D = Dn / den):
    # the chance total E = sum(Dn * outer(r, c)) in whole numbers, on each
    # margin divided by the greatest common divisor of its counts, whenever its
    # partial sums fit below 2^53. Then de = E / (den n^2) comes from the exact
    # total, and an exact zero means that kappa is not defined.
    ex <- if (m$type == "count" && !is.null(w$Dn)) .kappa_exact_chance(w$Dn, m$count_x, m$count_y) else NULL
    if (!is.null(ex)) {
      if (ex$E == 0) stop("Kappa is not defined for these margins: the expected agreement is exactly one.")
      de <- (ex$E / w$den) * (ex$gx / m$n) * (ex$gy / m$n)
      out$kappa_Dn <- w$Dn                               # for the exact value of a table (bvd_value())
      out$kappa_den <- w$den
      # the full chance total E gx gy = sum(Dn * outer(r, c)), when it is a
      # whole number below 2^53: kappa is then (E - n S) / E for the total
      # S = sum(Dn * N) of a table (.kappa_from_total())
      ef <- abs(ex$E) * ex$gx * ex$gy
      out$kappa_E <- if (ef < 2^53) ex$E * ex$gx * ex$gy else NULL
    } else {
      .kappa_cancellation_guard(w$D, ind, de)            # disagreements of both signs only
    }
    if (de == 0) {
      stop("Kappa is not defined for these margins: the expected agreement is exactly one.")
    }
    out$G <- w$D; out$A <- 1; out$B <- -1 / de            # kappa = 1 - sum(D * P) / de
    u <- .Machine$double.eps / 2
    # The error of the kernel D: as Dn / den (named weights, and weights stated
    # as fractions), an entry is exact when D * den equals Dn without rounding
    # (a power of two as den, for example), and otherwise within u |D|; as
    # 1 - W (a weight matrix), its exact rounding error (.two_sum()).
    out$G_err <- if (!is.null(ms$denominator) || is.character(ms$weights)) {
      tp <- .two_prod(w$D, w$den)
      ifelse(tp$prod == w$Dn & tp$err == 0, 0, u * abs(w$D))
    } else {
      W <- ms$weights; storage.mode(W) <- "double"
      abs(.two_sum(1, -W)$err) + 0 * w$D
    }
    # the relative error of the slope B = -1 / de: de from the exact total
    # rounds four times; otherwise the first-order bound of its sum, (nc + 4) u
    # sum(|D| ind) / |de| (.kappa_cancellation_guard()), and the division once
    out$B_rel <- if (!is.null(ex)) 5 * u else
      (sum(ind > 0) + 4) * u * sum(abs(w$D) * ind) / abs(de) + u
    # the statistic sum(S * N) and the total sum(Dn * N) of a count table must be
    # whole numbers that double precision holds exactly
    big <- !is.null(w$S) && m$type == "count" && max(abs(c(w$S, w$Dn))) * m$n >= 2^53
    # weights stated as fractions ask for exactness: no silent fallback to a band
    if (big && !is.null(ms$denominator)) .fraction_too_large(max(abs(c(w$S, w$Dn))), m$n)
    if (!is.null(w$S) && !big) {
      # D = wa + wb * S elementwise
      out$S <- w$S; out$SA <- 1 - w$wa / de; out$SB <- -w$wb / de
      out$d0 <- w$d0; out$d1 <- w$d1; out$stat_label <- w$stat_label
      out$whole_form <- list(kind = "kappa", Dn = w$Dn, den = w$den, alpha = w$alpha)
    }
  } else if (ms$kind == "rho") {
    out <- .bind_correlation(out, m$scores_x, m$scores_y, m,
                             c("sum of the products of the two scores",
                               "sum of the products of the two scores, each counted from its lowest value"))
  } else if (ms$kind == "spearman") {
    # The midranks are the scores. For counts they are doubled, so that they
    # are whole numbers built from the counts; they bypass .check_scores(),
    # which would reject the equal midranks of categories around an empty one.
    # (for a probability margin, the midranks cumsum(p) - p / 2 of values at
    # most 1 carry at most (k + 1) u each; doubled midranks of counts are exact)
    dmid <- if (m$type == "count") c(0, 0) else (c(r, k) + 1) * (.Machine$double.eps / 2)
    out <- .bind_correlation(out, .midranks(m$px, m$count_x, m$type), .midranks(m$py, m$count_y, m$type), m,
                             c("sum of the products of the doubled midranks",
                               "sum of the products of the doubled midranks, each counted from its lowest value"),
                             delta = dmid)
  } else {
    G0 <- if (is.function(ms$g)) outer(m$scores_x, m$scores_y, ms$g) else ms$g
    if (!is.matrix(G0) || nrow(G0) != r || ncol(G0) != k) {
      stop(sprintf("The kernel of \"%s\" must give a %d by %d matrix on these categories.",
                   ms$label, r, k))
    }
    storage.mode(G0) <- "double"; dimnames(G0) <- NULL
    if (any(!is.finite(G0))) stop(sprintf("The kernel of \"%s\" has missing or infinite values.", ms$label))
    ab <- if (is.null(ms$affine)) c(0, 1) else if (is.function(ms$affine)) ms$affine(m) else ms$affine
    if (!is.numeric(ab) || length(ab) != 2L || any(!is.finite(ab)) || ab[2L] == 0) {
      stop(sprintf("The affine constants of \"%s\" must be two finite numbers, the second not zero.",
                   ms$label))
    }
    live <- outer(m$px > 0, m$py > 0, "&")                     # cells that can hold mass
    c0 <- min(G0[live])
    out$G <- G0 - c0; out$B <- ab[2L]
    # A = alpha + beta c0, with its rounding errors: `A_exact` says whether it
    # is exact, which a held limit at A needs to be an exact zero of the
    # kernel sum (.rows_probability() and .zero_faces() of bvd_solver.R)
    tp <- .two_prod(ab[2L], c0); ts <- .two_sum(ab[1L], tp$prod)
    # The product beta c0 must stay in the range where its rounding error is
    # itself a double (at least 2^-968 in size): below it the product
    # underflows, and an intercept that is not zero would pass for an exact
    # zero.
    if (c0 != 0 && abs(tp$prod) < 2^-968) {
      stop(sprintf(paste0("The kernel of \"%s\" and its slope beta are so small that their product leaves ",
                          "the normal range of double precision (smallest kernel value %s, |beta| = %s). ",
                          "Rescale the kernel and its affine constants together, for example multiply g by ",
                          "a power of two and divide beta by the same power."),
                   ms$label, format(c0, digits = 3), format(abs(ab[2L]), digits = 3)), call. = FALSE)
    }
    out$alpha <- ab[1L]                                   # the intercept as given, for .value()
    out$A <- ts$sum                                       # = ab[1L] + ab[2L] * c0, as computed before
    out$A_exact <- isTRUE(tp$err == 0 && ts$err == 0)
    out$A_err <- if (is.finite(tp$err) && is.finite(ts$err)) abs(tp$err) + abs(ts$err) else Inf
    # the shift by c0 with its exact rounding error: zero for a kernel whose
    # shift did not round, which is then exactly the kernel as stated
    out$G_err <- abs(.two_sum(G0, -c0)$err)
    if (range_check) .check_kernel_range(abs(out$G[live]), out$A, out$B, m, ms$label)
    # The whole-number statistic sum(S * N) of a count table must be a whole
    # number that double precision holds exactly: (largest S) * n below 2^53.
    # Beyond that the kernel is held as a real-valued one.
    fits <- m$type != "count" || (max(G0[live]) - c0) * m$n < 2^53
    if (all(.is_whole(G0[live])) && max(G0[live]) - c0 < 2^52 && fits) {
      out$S <- out$G; out$SA <- out$A; out$SB <- out$B
      out$S[!live] <- 0                                   # cells that must be empty
      n <- if (m$type == "count") m$n else 1
      if (abs(c0) * n < 2^52) out$d0 <- c0
      # an indicator counts subjects; any other whole-number g is summed over them
      out$stat_label <- if (all(G0[live] %in% c(0, 1))) {
        "number of subjects counted by g"
      } else if (out$d0 == c0) "sum of g over the subjects" else "sum of g over the subjects, g counted from its lowest value"
    }
    out$G[!live] <- 0                                     # their kernel values cannot matter
    out$G_err[!live] <- 0
    # the kernel as given, for bvd_superadditive(): the shift by c0 above can
    # round, and a mixed difference is computed on the entries as given. The
    # cells that must be empty hold c0, as G holds 0 there.
    out$G_raw <- G0; out$G_raw[!live] <- c0
  }
  out
}

# The binding of a Pearson correlation of the scores sx and sy, shared by
# "rho" (the scores of the margins) and "spearman" (the midranks). G is the
# product of the standardized scores. Where the scores differ by whole
# numbers, S is the reduced sum of products, both scores counted from their
# first value. The displayed statistic is the raw sum of products when the
# scores themselves are whole numbers. For count margins its offset (raw sum
# minus reduced sum) is computed from the count margins in whole numbers:
#   sum_ij x_i y_j N_ij = n x_1 y_1 + x_1 sum_j dy_j c_j + y_1 sum_i dx_i r_i
#                         + sum_ij dx_i dy_j N_ij.
# The statistic is offered (S not NULL) only when it is exact in double
# precision: every product dx_i dy_j below 2^53, and for count margins the
# reduced sum, at most n max|dx| max|dy|, below 2^52. The raw sum is displayed
# only when the offset and the reduced sum together stay below 2^52. (Each
# bound is a product or sum of nonnegative doubles compared with a power of
# two, so rounding cannot hide an excess.)
.bind_correlation <- function(out, sx, sy, m, labels, delta = c(0, 0)) {
  zx <- .standardize(sx, m$px, delta[1L]); zy <- .standardize(sy, m$py, delta[2L])
  out$G <- outer(zx$z, zy$z)                              # rho = E[z_X z_Y]
  # The kernel is computed with rounding: each z_i carries at most ez_i
  # (.standardize()), so z_i z_j carries at most |z_i| ez_j + ez_i |z_j| plus
  # the rounding of the product, doubled for the second-order terms.
  out$G_err <- 2 * (outer(abs(zx$z), zy$ez) + outer(zx$ez, abs(zy$z)) + (.Machine$double.eps / 2) * abs(out$G))
  dx <- sx - sx[1L]; dy <- sy - sy[1L]
  n <- if (m$type == "count") m$n else 1
  whole <- all(.is_whole(dx)) && all(.is_whole(dy))
  pmax <- max(abs(dx)) * max(abs(dy))                     # the largest product
  fits <- whole && pmax < 2^53 && (m$type != "count" || pmax * n < 2^52)
  if (fits) {
    # reduced sum of products: both scores counted from their first value
    mx <- sum(dx * m$px); my <- sum(dy * m$py)
    sdxy <- zx$sd * zy$sd
    out$S <- outer(dx, dy); out$SA <- -mx * my / sdxy; out$SB <- 1 / sdxy
    x1 <- sx[1L]; y1 <- sy[1L]
    out$stat_label <- labels[2L]
    if (all(.is_whole(sx)) && all(.is_whole(sy))) {
      if (m$type == "count") {
        # every term is a whole number; the bound guards their exact sum
        big <- abs(x1) * sum(abs(dy) * m$count_y) + abs(y1) * sum(abs(dx) * m$count_x) + m$n * abs(x1 * y1)
        # the offset and the reduced sum (at most n * pmax) together
        if (big + pmax * m$n < 2^52) {
          off <- m$n * x1 * y1 + x1 * sum(dy * m$count_y) + y1 * sum(dx * m$count_x)
          out$d0 <- off / m$n; out$d0_count <- off
          out$stat_label <- labels[1L]
        }
      } else {
        raw_shift <- x1 * my + y1 * mx + x1 * y1          # per subject: raw sum minus reduced sum
        if (abs(raw_shift) < 2^52) {
          out$d0 <- raw_shift
          out$stat_label <- labels[1L]
        }
      }
    }
  }
  out
}

# The midranks of the categories of one margin, used as the scores of
# Spearman's correlation. For counts c they are doubled, 2 R_i =
# 2 sum_{a < i} c_a + c_i + 1, whole numbers. For probabilities p they are
# F(i - 1) + p_i / 2.
.midranks <- function(p, counts, type) {
  if (type == "count") 2 * cumsum(counts) - counts + 1 else cumsum(p) - p / 2
}

# The whole-number statistic t (reduced, as stored in S) as displayed, for
# margins m: the offset n * d0 plus d1 * t. For the correlations of count
# margins the offset is the whole number d0_count.
.stat_shown <- function(b, m, t) {
  off <- if (m$type == "count" && !is.null(b$d0_count)) b$d0_count else m$n * b$d0
  off + b$d1 * t
}

# Standardized scores for the correlation, computed so that a large origin or
# a tiny unit of the scores loses no digits: the scores are first counted from
# an occupied category and divided by their spread. Returns z with mean 0 and
# variance 1 under the margin p, the standard deviation `sd` in score units,
# and `ez`, a bound on the rounding error of each z_i, to first order, with
# u = eps / 2, k categories and `delta` a bound on the error of the scores as
# passed: the counted scores xr = xs / spread lie in [-1, 1] and carry at most
# 2 u + delta / spread; mu at most (k + 2) u + delta / spread; cc = xr - mu at
# most E = (k + 6) u + 2 delta / spread; v = sum(cc^2 p) at most
# 2 E sqrt(v) + k u v (Cauchy-Schwarz), so sqrt(v) at most
# E + (k / 2 + 1) u sqrt(v); and z = cc / sqrt(v) at most
# E / sd + |z| (E / sd + (k / 2 + 2) u), with sd = sqrt(v).
.standardize <- function(scores, p, delta = 0) {
  occ <- which(p > 0)
  if (length(occ) < 2L) {
    stop("The correlation is not defined for these margins: one variable has a single category with all the subjects.")
  }
  xs <- scores - scores[occ[1L]]
  spread <- max(abs(xs[occ]))
  xr <- xs / spread
  mu <- sum(xr[occ] * p[occ])
  cc <- xr - mu
  v <- sum(cc[occ]^2 * p[occ])
  z <- cc / sqrt(v)
  u <- .Machine$double.eps / 2; k <- length(scores); sdr <- sqrt(v)
  E <- (k + 6) * u + 2 * delta / spread
  list(z = z, sd = spread * sqrt(v), ez = E / sdr + abs(z) * (E / sdr + (k / 2 + 2) * u))
}

# The coefficient on a table of proportions P. A user-defined measure is
# computed from its kernel and its intercept as given, with the rounding
# errors carried along (.dot_affine()): a large common part of g that alpha
# cancels then costs no digits, and neither does the shift of the kernel by
# its smallest value.
.value <- function(b, P) {
  if (!is.null(b$G_raw)) {
    v <- .dot_affine(b$alpha, b$B, b$G_raw, P)
    if (is.finite(v)) return(v)
  }
  b$A + b$B * sum(b$G * P)
}

# alpha + beta * sum(G * W) / n in double precision, with the rounding error
# of every product (.two_prod()) and of every partial sum (.two_sum() of
# bvd_solver.R) added up in a second sum that enters at the end. The result
# is as accurate as a computation with about twice the digits, rounded once:
# terms of opposite signs that cancel leave the small remainder intact. W is
# a table of proportions (n = 1) or of counts of n subjects.
.dot_affine <- function(alpha, beta, G, W, n = 1) {
  tp <- .two_prod(as.vector(G), as.vector(W))
  s <- 0; e <- 0
  for (i in seq_along(tp$prod)) {
    ts <- .two_sum(s, tp$prod[i])
    s <- ts$sum; e <- e + (ts$err + tp$err[i])
  }
  if (n != 1) {                                 # (s + e) / n, with the remainder of the division
    q <- s / n; tq <- .two_prod(q, n)
    e <- (((s - tq$prod) - tq$err) + e) / n; s <- q
  }
  tb <- .two_prod(beta, s); ta <- .two_sum(alpha, tb$prod)
  ta$sum + ((ta$err + tb$err) + beta * e)
}

# The kernel of a measure as the objective of a program. For a user-defined
# kernel whose shift by its smallest value rounded (`G_err`), the kernel as
# given: the solver's reduction by the row and column effects then starts
# from the exact entries, and what the shift lost is not lost.
.objective_kernel <- function(b) {
  if (!is.null(b$G_raw) && any(b$G_err != 0)) b$G_raw else b$G
}

# The coefficient on a table of counts N of n subjects. For a kappa whose
# disagreement weights are the whole numbers Dn over den (`kappa_Dn`, set by
# .bind() when the chance total is exact), the kernel sum is
# sum(Dn * N) / (den n), from whole numbers when they stay below 2^53: weights
# of both signs then cancel exactly. In rounded proportions the same sum
# keeps a rounding error that the small chance term of such a kappa can
# magnify without limit.
# The positive and the negative terms of the sum are added separately, so
# that each partial sum is a whole number below 2^53 whenever the two
# subtotals are, and their difference is then exact. When they do not fit,
# the value comes from rounded proportions, and the call stops if weights of
# both signs make its rounding error exceed 1e-9 of the value.
.value_count <- function(b, N, n) {
  N <- unname(unclass(as.matrix(N))); storage.mode(N) <- "double"
  if (is.null(b$kappa_Dn)) {
    if (!is.null(b$G_raw)) {                   # a user-defined measure, from the counts
      v <- .dot_affine(b$alpha, b$B, b$G_raw, N, n)
      if (is.finite(v)) return(v)
    }
    return(.value(b, N / n))
  }
  pos <- sum(pmax(b$kappa_Dn, 0) * N); neg <- sum(pmax(-b$kappa_Dn, 0) * N)
  if (pos < 2^53 && neg < 2^53) return(.kappa_from_total(b, pos - neg, n))
  v <- .value(b, N / n)
  if (pos > 0 && neg > 0) {
    err <- abs(b$B) * (length(N) + 4) * (.Machine$double.eps / 2) * (pos + neg) / b$kappa_den / n
    if (!is.finite(err) || err > 1e-9 * max(1, abs(v))) {
      stop(paste0("Kappa cannot be computed reliably for this table of counts: its disagreement weights ",
                  "have both signs, the sums over the subjects do not fit exact arithmetic in double ",
                  "precision, and the rounding error of the value is not below 1e-9 of it."), call. = FALSE)
    }
  }
  v
}

# Kappa from the whole-number total S = sum(Dn * N) of a table of n subjects
# (a vector of totals gives a vector of values). With the full chance total E
# of the margins (`kappa_E`), kappa = (E - n S) / E from whole numbers, with
# one final division, when n S and E - n S stay below 2^53. Otherwise
# A + B (S / (den n)), in which only the divisions round.
.kappa_from_total <- function(b, S, n) {
  E <- b$kappa_E
  out <- b$A + b$B * (S / b$kappa_den / n)
  if (!is.null(E)) {
    fits <- abs(n) * abs(S) < 2^53 & abs(E) + abs(n) * abs(S) < 2^53
    out[fits] <- (E - n * S[fits]) / E
  }
  out
}

# A bound on the error that the rounding of a user-defined kernel and of its
# intercept at binding (`G_err`, `A_err` of .bind()) leaves in the measure
# when it is formed from the shifted kernel G, as the directions of
# bvd_region() are: at the table of proportions P, or over all tables (P
# NULL). Zero for the built-in measures, whose kernels are formed without
# such a loss. Values (.value()) and the objective of bvd_bounds()
# (.objective_kernel()) do not use the shifted kernel when it lost anything.
.value_error <- function(b, P = NULL) {
  if (is.null(b$G_raw)) return(0)
  ge <- if (is.null(P)) max(b$G_err) else sum(b$G_err * P)
  abs(b$B) * ge + if (is.null(b$A_err)) 0 else b$A_err
}

# Stop for a user-defined measure whose shifted kernel cannot stand for it:
# the kernel was counted from its smallest value, and what that subtraction
# lost exceeds 1e-9 of the value v. Used by bvd_region().
.check_value <- function(b, v, P) {
  err <- .value_error(b, P)
  if (!is.finite(err) || err > 1e-9 * max(1, abs(v))) {
    stop(sprintf(paste0("\"%s\" cannot be used here reliably in double precision: its kernel has ",
                        "values of very different sizes, and counted from its smallest value it loses up ",
                        "to %s of a value of %s. Recenter or rescale the kernel, for example subtract the ",
                        "large common part of a row or of a column and add its contribution to alpha."),
                 b$label, format(err, digits = 3), format(v, digits = 3)), call. = FALSE)
  }
  invisible(TRUE)
}

# The coefficient at the values t of the whole-number statistic sum(S * N) of
# a count table of n subjects: SA + SB t / n. For a kappa whose smallest
# disagreement weight alpha is not zero, SA = A - B wa can be far larger than
# the coefficient, and the sum would lose its digits; the value then comes
# from the total sum(Dn * N) = n alpha + t, a whole number below 2^53
# (.bind()), as A + SB (n alpha + t) / n.
.value_stat <- function(b, t, n) {
  wf <- b$whole_form
  if (!is.null(wf) && identical(wf$kind, "kappa")) {
    # in whole numbers through the chance total, as bvd_value() computes it
    if (!is.null(b$kappa_Dn)) return(.kappa_from_total(b, n * wf$alpha + t, n))
    if (wf$alpha != 0) return(b$A + b$SB * ((n * wf$alpha + t) / n))
  }
  b$SA + b$SB * t / n
}

# Agreement measures need a square table whose categories match by position.
.require_square <- function(m, label) {
  r <- length(m$px); k <- length(m$py)
  if (r != k) {
    stop(sprintf("\"%s\" needs a square table with the same categories in rows and columns; this one is %d by %d.",
                 label, r, k))
  }
  if (!is.null(m$names_x) && !is.null(m$names_y) && !identical(m$names_x, m$names_y)) {
    stop(sprintf(paste0("\"%s\" matches categories by position, but the row and column names differ.\n",
                        "  rows:    %s\n  columns: %s\n",
                        "Reorder the table so that the names agree."),
                 label, paste(m$names_x, collapse = ", "), paste(m$names_y, collapse = ", ")))
  }
  invisible(TRUE)
}

# Weights of kappa, as disagreement weights D = 1 - w. Where there is one, D
# is written as D = wa + wb * S with S a whole-number matrix that starts at
# zero, and the displayed statistic is n * d0 + d1 * sum(S * N). With it come
# the whole-number disagreement weights Dn = den * D, with Dn = alpha + S
# elementwise, which the comparisons in whole numbers use.
.kappa_weights <- function(weights, k, denominator = NULL) {
  i <- seq_len(k)
  if (!is.null(denominator)) {
    # Weights stated as fractions, w = numerators / denominator. As in the
    # linear branch, the unit 1 / den is rational: Dn and den are whole numbers
    # computed exactly (.fraction_dis()), D = Dn / den only approximately, and
    # every comparison in whole numbers uses Dn, alpha and S, never D.
    if (nrow(weights) != k) {
      stop(sprintf("The weight matrix is %d by %d, but the table has %d categories.",
                   nrow(weights), ncol(weights), k))
    }
    fd <- .fraction_dis(weights, denominator)
    Dn <- fd$Dn; den <- fd$den; alpha <- min(Dn)
    # D = alpha / den + (1 / den) * S with S = Dn - alpha, which starts at zero;
    # the displayed statistic is the total disagreement sum(Dn * N) = n * alpha + t
    return(list(D = Dn / den, S = Dn - alpha, wa = alpha / den, wb = 1 / den, d0 = alpha, d1 = 1,
                stat_label = if (den == 1) "total disagreement weight" else
                  sprintf("total disagreement weight, in units of 1/%s", format(den, scientific = FALSE)),
                Dn = Dn, den = den, alpha = alpha))
  }
  if (is.character(weights)) {
    if (weights == "unweighted") {
      # S counts the disagreeing subjects; displayed are the agreeing ones
      return(list(D = 1 - diag(k), S = 1 - diag(k), wa = 0, wb = 1, d0 = 1, d1 = -1,
                  stat_label = "number of agreeing subjects",
                  Dn = 1 - diag(k), den = 1, alpha = 0))
    }
    if (k < 2L) stop("Weighted kappa needs at least two categories.")
    d <- abs(outer(i, i, "-")); storage.mode(d) <- "double"
    if (weights == "linear") {
      return(list(D = d / (k - 1), S = d, wa = 0, wb = 1 / (k - 1), d0 = 0, d1 = 1,
                  stat_label = "total distance, sum of |i - j|",
                  Dn = d, den = as.numeric(k - 1), alpha = 0))
    }
    return(list(D = d^2 / (k - 1)^2, S = d^2, wa = 0, wb = 1 / (k - 1)^2, d0 = 0, d1 = 1,
                stat_label = "total squared distance, sum of (i - j)^2",
                Dn = d^2, den = as.numeric((k - 1)^2), alpha = 0))
  }
  if (nrow(weights) != k) {
    stop(sprintf("The weight matrix is %d by %d, but the table has %d categories.",
                 nrow(weights), ncol(weights), k))
  }
  W <- weights; storage.mode(W) <- "double"; dimnames(W) <- NULL
  # Whole-number weights below 2^52: 1 - W is then computed exactly.
  if (all(.is_whole(W)) && max(abs(W)) < 2^52) {
    wmax <- max(W)
    return(list(D = 1 - W, S = wmax - W, wa = 1 - wmax, wb = 1, d0 = wmax, d1 = -1,
                stat_label = "weighted agreement count",
                Dn = 1 - W, den = 1, alpha = 1 - wmax))
  }
  # Other weights: the disagreement weights D = 1 - W get a whole-number
  # statistic only when D, as the user's weights define it, is exactly a
  # positive multiple u of a matrix Dn of whole numbers, D = u * Dn. Kappa does
  # not change when D is multiplied by a positive number, so the coefficient
  # with weights W and the one with disagreement weights Dn are the same
  # coefficient, and conditions on count tables decided with Dn are decided for
  # the weights as given. Examples are fractions with a power of two as
  # denominator (1, 1/2, 1/4, 0) and weights whose disagreements share a common
  # factor. A weight that double precision stores only near a fraction, such
  # as 1/3, is used as stored and gets no whole-number statistic. D itself is
  # kept as given.
  D <- 1 - W
  sc <- .exact_scale(W, D)
  if (is.null(sc)) return(list(D = D, S = NULL))
  Dn <- sc$Dn; alpha <- min(Dn)
  # D = u * alpha + u * S with S = Dn - alpha, which starts at zero; the
  # displayed statistic is the total disagreement sum(Dn * N) = n * alpha + t
  list(D = D, S = Dn - alpha, wa = sc$unit * alpha, wb = sc$unit, d0 = alpha, d1 = 1,
       stat_label = if (sc$unit == 1) "total disagreement weight" else
         sprintf("total disagreement weight, in units of %s", sc$text),
       Dn = Dn, den = 1 / sc$unit, alpha = alpha)
}

# The exact common scale of the disagreement weights D = 1 - W, or NULL.
# Returns list(Dn, unit, text) with D = unit * Dn exactly, Dn whole numbers
# with no common factor and at most `max_whole` in size, and `text` the unit
# for printing. Every step is exact or checked: (1) 1 - W must be computed
# without rounding (an error-free sum, .two_sum()); (2) every nonzero double
# is a whole number times a power of two, so D divided by the smallest power
# of two that divides all its entries is a matrix of whole numbers (division
# by a power of two is exact); (3) their greatest common divisor is taken out;
# (4) unit * Dn is compared with D. A scale whose whole numbers exceed
# `max_whole` is not used: the programs would need coefficients of that size.
.exact_scale <- function(W, D, max_whole = 2^20) {
  if (any(.two_sum(1, -W)$err != 0)) return(NULL)        # 1 - W was rounded
  nz <- abs(D[D != 0])
  if (!length(nz)) return(NULL)
  u0 <- min(vapply(nz, .pow2_unit, numeric(1)))
  Dn <- D / u0                                           # whole numbers, exactly
  if (max(abs(Dn)) >= 2^53) return(NULL)
  g <- .gcd(abs(Dn))
  Dn <- Dn / g; unit <- u0 * g
  if (max(abs(Dn)) > max_whole || any(unit * Dn != D)) return(NULL)
  text <- if (unit < 1 && (1 / unit) == round(1 / unit) && unit * round(1 / unit) == 1) {
    sprintf("1/%s", format(1 / unit, scientific = FALSE))
  } else format(unit, digits = 17)
  list(Dn = Dn, unit = unit, text = text)
}

# The largest power of two that divides a positive double x, that is the
# largest 2^q with x / 2^q a whole number. Starts at the power of two at or
# below x and halves it; every division by a power of two is exact, and the
# loop ends, at the latest, at the unit of the last place of x.
.pow2_unit <- function(x) {
  p <- 2^floor(log2(x))
  while (p > x) p <- p / 2                               # log2 can round up
  while (2 * p <= x) p <- 2 * p
  while ((x / p) != round(x / p)) p <- p / 2
  p
}

# Check weights stated as fractions: a square matrix of whole-number
# numerators and one positive whole-number denominator, all below 2^52 in
# absolute value, so that denominator - numerators is computed exactly.
.check_fraction_weights <- function(weights, denominator) {
  if (!is.numeric(denominator) || length(denominator) != 1L || !is.finite(denominator) ||
      denominator <= 0 || denominator != round(denominator) || denominator >= 2^52) {
    stop("`denominator` must be one positive whole number (below 2^52).")
  }
  if (!is.matrix(weights) || !is.numeric(weights) || nrow(weights) != ncol(weights) ||
      any(!is.finite(weights))) {
    stop("With `denominator`, `weights` must be a square numeric matrix of whole-number numerators ",
         "without missing entries.")
  }
  if (any(weights != round(weights)) || any(abs(weights) >= 2^52)) {
    stop("With `denominator`, the entries of `weights` are the numerators of the weights and must be ",
         "whole numbers (below 2^52 in absolute value); the weights are `weights / denominator`.")
  }
  invisible(TRUE)
}

# The whole-number disagreement weights of weights stated as fractions,
# w = numerators / denominator: 1 - w = (denominator - numerators) / denominator.
# The numerators Dn0 = denominator - numerators are whole numbers below 2^53,
# computed exactly. Dn0 and the denominator are divided by their joint
# greatest common divisor, which keeps both whole (each division is exact),
# so that 1 - w = Dn / den exactly as fractions. A reduced number above
# `max_whole` (the limit of .exact_scale()) stops: the programs would need
# coefficients of that size.
.fraction_dis <- function(weights, denominator, max_whole = 2^20) {
  N <- weights; storage.mode(N) <- "double"; dimnames(N) <- NULL
  Dn0 <- denominator - N                                 # exact: both terms are below 2^52
  g <- .gcd(abs(c(as.vector(Dn0), denominator)))         # at least 1, since denominator > 0
  Dn <- Dn0 / g; den <- denominator / g
  big <- max(abs(Dn), den)
  if (big > max_whole) {
    stop(sprintf(paste0("The weights stated as fractions need whole numbers up to %s after the common factor ",
                        "of the denominator and of the numerators of 1 - w (denominator - numerators) is ",
                        "taken out. The package compares a kappa in whole numbers only up to 2^20 = 1048576; ",
                        "state the fractions with a smaller denominator."),
                 format(big, scientific = FALSE)))
  }
  list(Dn = Dn, den = den)
}

# The exact chance total of a kappa with whole-number disagreement weights Dn
# for count margins cx and cy: E = sum(Dn * outer(cx / gx, cy / gy)), with gx
# and gy the greatest common divisors of the counts of each margin (the true
# total is gx gy E, of the same sign). Returns list(E, gx, gy), or NULL when a
# partial sum could reach 2^53: the bound is the sum of the absolute terms,
# which bounds every partial sum and every product with a nonzero weight, and
# rounding a sum of nonnegative doubles cannot hide that it reaches 2^53.
.kappa_exact_chance <- function(Dn, cx, cy) {
  gx <- .gcd(cx); gy <- .gcd(cy)
  if (gx == 0 || gy == 0) return(NULL)
  rx <- cx / gx; ry <- cy / gy                           # exact: each count is a multiple
  if (sum(abs(Dn) * outer(rx, ry)) >= 2^53) return(NULL)
  list(E = sum(Dn * outer(rx, ry)), gx = gx, gy = gy)
}

# The whole numbers of a kappa at a table of counts N: the table divided by the
# greatest common divisor of its counts (kappa depends on N / n only), then
# E = sum(Dn * outer(r, c)), S = sum(Dn * N) and n, so that kappa =
# (E - n S) / E exactly up to the final division. NULL when E, n S or E - n S
# could reach 2^53 (bounded through the sums of absolute terms, as above).
.kappa_exact_table <- function(Dn, N) {
  N <- unname(unclass(as.matrix(N))); storage.mode(N) <- "double"
  g <- .gcd(N)
  if (g == 0) return(NULL)
  N <- N / g; n <- sum(N)
  rr <- rowSums(N); cc <- colSums(N)
  aE <- sum(abs(Dn) * outer(rr, cc)); aS <- sum(abs(Dn) * N)
  if (aE >= 2^53 || n * aS >= 2^53 || aE + n * aS >= 2^53) return(NULL)
  list(E = sum(Dn * outer(rr, cc)), S = sum(Dn * N), n = n)
}

# Disagreement weights D of both signs (weights above 1) can make the chance
# disagreement de = sum(D * ind) cancel. The rounding error of de, from forming
# ind = outer(p, q), the products, the sum of the nc terms and D = 1 - w, is
# at most (nc + 4) u sabs to first order, with u = eps / 2 and sabs =
# sum(|D| ind). The call stops unless that bound is at most 1e-10 |de|, so that
# kappa = 1 - sum(D P) / de keeps a relative error far below the tolerances
# of the package (1e-8 and 1e-9). Weights with disagreements of one sign have
# sabs = |de| and no cancellation, and are not checked.
.kappa_cancellation_guard <- function(D, ind, de) {
  live <- ind > 0
  if (!(any(D[live] > 0) && any(D[live] < 0))) return(invisible(TRUE))
  sabs <- sum(abs(D) * ind)
  if ((sum(live) + 4) * (.Machine$double.eps / 2) * sabs > 1e-10 * abs(de)) {
    stop(sprintf(paste0("Kappa cannot be computed reliably for these margins: its disagreement weights ",
                        "1 - w have both signs, and its chance disagreement, the sum of (1 - w_ij) p_i q_j, ",
                        "is %s while the sum of the absolute values of its terms is %s, so its rounding ",
                        "error in double precision is not below 1e-10 of it. With margins of counts and ",
                        "weights that are whole numbers or stated as fractions (`denominator`), kappa is ",
                        "computed in whole numbers when the numbers fit."),
                 format(de, digits = 3), format(sabs, digits = 3)), call. = FALSE)
  }
  invisible(TRUE)
}

# A user-defined kernel must keep its products with the probabilities in the
# normal range of double precision: with g the nonzero entries |G| on the
# cells that can hold mass, p_min the smallest positive margin probability and
# beta the slope, every g * p_min and |beta| g p_min must be at least the
# smallest normal double, and (number of entries) * max(g) and the same times
# |beta| must stay below the largest double; the intercept A must be finite.
# Otherwise a kernel sum can underflow to an apparent exact zero or overflow,
# and the call stops with a message that asks for a rescaled kernel.
.check_kernel_range <- function(g, A, B, m, label) {
  g <- g[g != 0]
  pmin <- min(m$px[m$px > 0], m$py[m$py > 0])
  big <- .Machine$double.xmax; tiny <- .Machine$double.xmin
  bad <- !is.finite(A) ||
    (length(g) && (min(g) * pmin < tiny || abs(B) * min(g) * pmin < tiny ||
                     !is.finite(length(g) * max(g)) || length(g) * max(g) >= big ||
                     !is.finite(abs(B) * length(g) * max(g)) || abs(B) * length(g) * max(g) >= big))
  if (bad) {
    stop(sprintf(paste0("The kernel of \"%s\" or its slope beta is so small or so large that its products ",
                        "with the probabilities leave the normal range of double precision (smallest ",
                        "nonzero entry %s after the shift by its smallest value, largest %s, |beta| = %s, ",
                        "smallest positive margin probability %s). Rescale the kernel and its affine ",
                        "constants together, for example multiply g by a power of two and divide beta by ",
                        "the same power."),
                 label, format(if (length(g)) min(g) else 0, digits = 3),
                 format(if (length(g)) max(g) else 0, digits = 3), format(abs(B), digits = 3),
                 format(pmin, digits = 3)), call. = FALSE)
  }
  invisible(TRUE)
}

# Stop for a kappa with weights stated as fractions whose whole-number
# statistic, at the number of subjects n, does not fit double precision:
# `limit` is the bound that the caller's guard uses (2^53 in .bind(), 2^52
# in .free_bind()).
.fraction_too_large <- function(dmax, n, limit = "2^53") {
  stop(sprintf(paste0("The weights stated as fractions cannot be compared in whole numbers for %s subjects: ",
                      "the reduced disagreement weights reach %s, and the sums over the subjects would ",
                      "reach %s, beyond exact arithmetic in double precision. State the fractions with a ",
                      "smaller denominator if the weights allow it."),
               format(n, scientific = FALSE), format(dmax, scientific = FALSE), limit))
}
