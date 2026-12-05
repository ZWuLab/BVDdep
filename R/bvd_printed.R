# ==============================================================================
# File: bvd_printed.R
# Purpose: A value as it was printed in a report. A coefficient printed to a
#   number of digits stands for the closed interval of half a unit of its last
#   digit. The object keeps the two limits as doubles, for the probability
#   programs, and as whole-number numerators over a power of ten, so that the
#   count programs can compare a coefficient with them in whole numbers.
#
# EXPORTED FUNCTIONS:
#   - bvd_printed()          Make the interval of a printed value
#   - print.bvd_printed()    Print it
#
# INTERNAL HELPERS:
#   - .printed_text()        Text of a number given with `digits`
#   - .parse_printed()       Digits, sign and unit of the text

#################### EXPORTED MAIN FUNCTIONS ####################

#' A value as printed in a report
#'
#' A report gives a dependence measure to a few digits, such as a kappa of
#' 0.315. The value behind it can be anything that rounds to 0.315.
#' `bvd_printed()` turns the printed value into the interval of these values.
#' Then the measure can be held in that interval in [bvd_bounds()],
#' [bvd_attainable()], and [bvd_region()]. The interval can also be a target
#' of [bvd_table()].
#'
#' @param value The value as printed. It is best given as text, such as
#'   `"0.315"`, `"-0.41"`, `".59"` or `"53%"`, so that its digits and its
#'   trailing zeros are known. A number is accepted together with `digits`.
#' @param digits The number of decimal places printed, when `value` is a
#'   number. With text, it can be left `NULL`. If it is given, it must equal
#'   the number of decimal places of the text.
#'
#' @return An object of class `bvd_printed`, a list with the following
#'   elements: the `text` as read; the number of decimal places `digits`;
#'   `percent`, which is `TRUE` for a value given in percent; the two limits
#'   `lower` and `upper` as numbers; and the same two limits as integer
#'   numerators `num_lower` and `num_upper` over the power of ten `den`.
#'
#' @details
#' A value printed with \eqn{d} decimal places stands for the closed interval
#' from the value minus \eqn{0.5 \times 10^{-d}} to the value plus
#' \eqn{0.5 \times 10^{-d}}. For example, `"0.315"` stands for
#' \eqn{[0.3145, 0.3155]}, and `"0.30"` stands for \eqn{[0.295, 0.305]}. A
#' percentage is read in its own units, so `"53%"` stands for
#' \eqn{[0.525, 0.535]}, and `"53.0%"` stands for \eqn{[0.5295, 0.5305]}.
#'
#' Both limits are included. Therefore, the interval is the set of values that
#' some rounding rule prints as the given text. That is, a value exactly
#' half-way between two printed values belongs to both of their intervals.
#' For example, 0.125 lies between `"0.12"` and `"0.13"` and belongs to both.
#' A report seldom says how it rounded, and this convention is the one that
#' excludes no value that the report could have meant.
#'
#' The accepted text is an optional sign, digits with an optional decimal
#' point, and an optional percent sign, with at most 15 significant digits,
#' so that the two limits are held exactly. A number is never read as a nearby
#' shorter decimal. For example, `bvd_printed(0.3149, digits = 3)` is an
#' error, because 0.3149 is not a value printed with three decimal places.
#'
#' For contingency tables, that is, tables of counts, the package compares a
#' held agreement or kappa with the two limits in integer arithmetic, when the
#' weights of the kappa allow it and the numbers of the comparison stay below
#' \eqn{2^{52}}. [bvd_bounds()] gives the details.
#'
#' @examples
#' bvd_printed("0.315")
#' bvd_printed("53%")
#' bvd_printed(0.30, digits = 2)
#'
#' # The range of exact agreement when kappa is reported as 0.208
#' bvd_bounds(ms_diagnosis$winnipeg, "agreement", given = "kappa",
#'            at = bvd_printed("0.208"))
#' @export
bvd_printed <- function(value, digits = NULL) {
  if (!is.null(digits)) {
    if (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) ||
        digits < 0 || digits != round(digits)) {
      stop("`digits` must be one whole number, zero or more.")
    }
  }
  if (is.character(value)) {
    if (length(value) != 1L || is.na(value)) stop("`value` must be one printed value, such as \"0.315\".")
    text <- trimws(value)
  } else if (is.numeric(value)) {
    if (length(value) != 1L || !is.finite(value)) stop("`value` must be one finite number.")
    if (is.null(digits)) {
      stop("A number does not show how many digits were printed. Give the value as text, ",
           "such as \"0.30\", or give `digits`.")
    }
    text <- .printed_text(value, digits)
  } else {
    stop("`value` must be the printed value as text, such as \"0.315\", or a number with `digits`.")
  }
  pr <- .parse_printed(text)
  if (!is.null(digits) && digits != pr$digits) {
    stop(sprintf("The text \"%s\" has %d decimal places, but `digits` is %d.", text, pr$digits, digits))
  }
  # Value = M / 10^d (in percent: M / 10^(d + 2)). The two limits are
  # (10 M - 5) / 10^(d + 1) and (10 M + 5) / 10^(d + 1), whole numbers over a
  # power of ten, for either sign of M.
  scale <- pr$digits + 1L + if (pr$percent) 2L else 0L
  den <- 10^scale
  num_lower <- 10 * pr$M - 5
  num_upper <- 10 * pr$M + 5
  if (abs(num_lower) >= 2^53 || abs(num_upper) >= 2^53 || den >= 2^53) {
    stop(sprintf("\"%s\" has too many digits to be represented exactly.", text))
  }
  structure(list(text = text, digits = pr$digits, percent = pr$percent,
                 lower = num_lower / den, upper = num_upper / den,
                 num_lower = num_lower, num_upper = num_upper, den = den),
            class = "bvd_printed")
}

#' @rdname bvd_printed
#' @param x A `bvd_printed` object.
#' @param ... Not used.
#' @export
print.bvd_printed <- function(x, ...) {
  cat(sprintf("Printed value \"%s\": the interval from %s to %s, both included\n", x$text,
              format(x$lower, digits = 15), format(x$upper, digits = 15)))
  invisible(x)
}

#################### INTERNAL HELPER FUNCTIONS ####################

# The text of a number printed with `digits` decimal places. The number must
# be that printed value: a number that only rounds to it is refused, so that a
# double is never read as a nearby shorter decimal.
.printed_text <- function(value, digits) {
  text <- formatC(value, format = "f", digits = digits)
  if (as.numeric(text) != value) {
    stop(sprintf(paste0("%s is not a value printed with %d decimal places (it would print as %s). ",
                        "Give the value as printed, as text."),
                 format(value, digits = 17), digits, text))
  }
  text
}

# Read the text: optional sign, digits with an optional point, optional "%".
# Returns the whole number M of the printed digits (the value is M / 10^digits,
# in percent units when `percent`), the number of decimal places, and the unit.
.parse_printed <- function(text) {
  if (!grepl("^[+-]?([0-9]+[.]?[0-9]*|[.][0-9]+)%?$", text)) {
    stop(sprintf(paste0("\"%s\" is not a printed number. Use digits with an optional sign, ",
                        "decimal point and percent sign, such as \"0.315\", \"-.41\" or \"53%%\"."), text))
  }
  percent <- endsWith(text, "%")
  body <- sub("%$", "", text)
  negative <- startsWith(body, "-")
  body <- sub("^[+-]", "", body)
  parts <- strsplit(body, ".", fixed = TRUE)[[1L]]
  int_part <- parts[1L]
  frac_part <- if (length(parts) > 1L) parts[2L] else ""
  if (is.na(frac_part)) frac_part <- ""
  digits <- nchar(frac_part)
  all_digits <- paste0(int_part, frac_part)
  if (nchar(sub("^0+", "", all_digits)) > 15L) {
    stop(sprintf("\"%s\" has too many digits to be represented exactly.", text))
  }
  M <- if (nzchar(all_digits)) as.numeric(all_digits) else 0
  if (negative) M <- -M
  list(M = M, digits = digits, percent = percent)
}
