# Measures of agreement and association

These functions create the dependence measures of the package: exact
agreement, Cohen's kappa and weighted kappa, the Pearson correlation,
Spearman's correlation, and a measure defined by the user. The other
functions of the package compute these measures, bound them, or hold
them fixed. Most calls do not need the functions themselves, because the
built-in measures can also be named by a short string: `"agreement"`,
`"kappa"`, `"kappa_linear"`, `"kappa_quadratic"`, `"rho"`, and
`"spearman"`. Kendall's tau is not of the linear form below. It has its
own help page,
[`bvd_tau()`](https://zwulab.github.io/BVDdep/reference/bvd_tau.md), and
the short names `"tau_a"` and `"tau_b"`.

## Usage

``` r
bvd_agreement()

bvd_kappa(weights = "unweighted", denominator = NULL)

bvd_rho()

bvd_spearman()

bvd_custom(g, affine = NULL, label = "custom coefficient", square = FALSE)

# S3 method for class 'bvd_measure'
print(x, ...)
```

## Arguments

- weights:

  For `bvd_kappa()`: `"unweighted"` (the default), `"linear"`,
  `"quadratic"`, or a square matrix of agreement weights with one row
  and one column per category and 1 for full agreement. The weights are
  used exactly as stored. That is, a weight near a fraction is never
  replaced by the fraction.

  When a kappa with a matrix of weights is held fixed on a contingency
  table, it is compared in integers in two cases. The first case is a
  matrix of integer weights. The second case is a matrix whose
  disagreement weights \\1 - w\_{ij}\\, as stored, are computed without
  rounding and are one positive number times integers of at most
  \\2^{20}\\. This holds for fractions with a power of two as
  denominator, such as 1, 1/2, 1/4, and 0. A common factor of the
  disagreement weights cancels in kappa. However, a weight that double
  precision stores only approximately, such as 1/3 or 0.1, is held
  within a band instead, and the condition then records `exact = FALSE`.
  To have such weights compared exactly, state them as fractions with
  `denominator`. With `denominator`, `weights` is the matrix of the
  integer numerators.

  Weights above 1 next to weights below 1 give disagreement weights of
  both signs, and then the chance disagreement can cancel. The call
  stops with a message when the chance disagreement cannot be computed
  in integers (see
  [`bvd_value()`](https://zwulab.github.io/BVDdep/reference/bvd_value.md))
  and its rounding error in double precision is not below \\10^{-10}\\
  of it.

- denominator:

  For `bvd_kappa()`: `NULL` (the default), or one positive integer. The
  agreement weights are then exactly `weights / denominator`, where
  `weights` is a square matrix of integer numerators. For example,
  `matrix(c(3, 1, 0, 1, 3, 1, 0, 1, 3), 3)` over 3 gives the weights 1,
  1/3, and 0. Such a kappa is compared in integers on contingency
  tables. The comparison uses the numerators of the disagreement
  weights, `denominator - weights`, which are divided, together with the
  denominator, by their common factor. Three size checks decide how the
  comparison is made.

  \(1\) These reduced integers may be at most \\2^{20}\\. Otherwise,
  `bvd_kappa()` stops.

  \(2\) Their totals over the subjects must stay below \\2^{53}\\, or
  below \\2^{52}\\ with one margin free. Otherwise, the call that uses
  the kappa with these margins stops with a message, instead of holding
  the kappa within a band.

  \(3\) A printed value
  ([`bvd_printed()`](https://zwulab.github.io/BVDdep/reference/bvd_printed.md))
  held on contingency tables is compared in integers only when its
  cross-products with the chance total of the margins stay below
  \\2^{52}\\. These cross-products grow with the number of printed
  digits and with the number of subjects. Otherwise, the printed
  interval is held within a band. With both margins fixed, its limits
  are converted to the integer statistic in double precision, with an
  allowance for roundoff. With one margin free, its limits are widened
  by `tol`, so a table returned can lie just outside the printed
  interval.

  The field `exact` of each condition of a result of
  [`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
  says which case occurred: `TRUE` for a comparison in integers, and
  `FALSE` for a band.

- g:

  For `bvd_custom()`: the kernel \\g\\ of the formula above. It is
  either an R function of two arguments, the score of the first variable
  and the score of the second, that works on vectors, or a matrix with
  one row per category of the first variable and one column per category
  of the second.

- affine:

  For `bvd_custom()`: `NULL` for the plain expectation of `g`,
  `c(alpha, beta)` with `beta` not zero, or a function of a
  [`bvd_margins()`](https://zwulab.github.io/BVDdep/reference/bvd_margins.md)
  object that returns `c(alpha, beta)`.

- label:

  A short name for printed results.

- square:

  For `bvd_custom()`: `TRUE` if the measure needs a square table with
  matching categories.

- x:

  For [`print()`](https://rdrr.io/r/base/print.html), a measure.

- ...:

  Not used.

## Value

An object of class `bvd_measure`.

## Details

Let \\P\_{ij}\\ denote the proportion of subjects that the first
variable puts in category \\i\\ and the second variable puts in category
\\j\\, and let \\p_i\\ and \\q_j\\ denote the two margins.

- `bvd_agreement()` is the proportion of exact agreement, \\\sum_i
  P\_{ii}\\.

- `bvd_kappa()` is Cohen's kappa, \\(p_o - p_e) / (1 - p_e)\\. Here
  \\p_o = \sum\_{ij} w\_{ij} P\_{ij}\\ is the observed weighted
  agreement, and \\p_e = \sum\_{ij} w\_{ij} p_i q_j\\ is the expected
  one. Unweighted kappa has \\w\_{ij} = 1\\ for \\i = j\\ and 0
  otherwise. For \\k\\ categories, linear weights are \\w\_{ij} = 1 -
  \|i - j\| / (k - 1)\\, and quadratic weights are \\w\_{ij} = 1 - (i -
  j)^2 / (k - 1)^2\\.

- `bvd_rho()` is the Pearson correlation of the category scores.

- `bvd_spearman()` is Spearman's correlation, that is, the Pearson
  correlation of the midranks, which the two margins fix. For a margin
  of counts \\r\\, the midrank of category \\i\\ is \\R_i = \sum\_{a \<
  i} r_a + (r_i + 1)/2\\. This is the average rank of the subjects in
  category \\i\\ when all subjects are ranked with ties. For a
  probability margin, the midrank is \\F(i - 1) + p_i / 2\\, where \\F\\
  is the distribution function. A common constant and a common factor of
  the midranks do not change the correlation. The scores of the margins
  are not used.

- `bvd_custom()` is \\\alpha + \beta \sum\_{ij} g(x_i, y_j) P\_{ij}\\
  for a function \\g\\, the kernel, of the score \\x_i\\ of the first
  variable and the score \\y_j\\ of the second.

Once the margins are given, each of these measures is linear in the
joint distribution, that is, a constant plus a linear function of the
cells \\P\_{ij}\\. This is what lets the package compute exact bounds by
linear programming.

**Measures of agreement use positions, not scores.** In
`bvd_agreement()` and `bvd_kappa()`, \\i\\ and \\j\\ are the positions
of the categories. That is, the first row category is matched with the
first column category, and so on. The table must be square. If both
dimensions have names, the names must be the same and in the same order.

**A measure defined by the user.** When the kernel `g` takes integer
values, the measure has an integer statistic, the sum of `g` over the
subjects. A condition on such a measure is then imposed on contingency
tables (tables of counts) through that statistic, without the band
`tol`. A limit given as a number is still converted to the statistic in
double precision, with the allowance for roundoff that
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
describes. The statistic requires the largest value of `g`, counted from
its smallest value, to stay below \\2^{52}\\, and its product with the
number of subjects to stay below \\2^{53}\\. Beyond that, a held measure
is kept within the band `tol` instead.

Double precision also limits the sizes of `g` and \\\beta\\. A call that
uses the measure on given margins stops with a message when they are so
small or so large that their product, or their products with the
probabilities, leave the normal range of double precision. The message
asks to rescale the kernel and its affine constants together. When the
measure is held fixed and the entries of `g` are of such different sizes
that double precision cannot hold the condition to the accuracy of the
solver or to `tol`, the bounds get the status `"unresolved"`. A note
then asks to rescale or recenter the kernel.

The values of the measure, and its range when it is the measure to
bound, are computed from `g` and \\\alpha\\ as given, with the rounding
errors of the sums carried along. Therefore, a large common part of `g`
that \\\alpha\\ cancels does not cost digits there. For such a measure,
[`bvd_region()`](https://zwulab.github.io/BVDdep/reference/bvd_region.md)
stops with a message when the kernel, counted from its smallest value,
has lost more than \\10^{-9}\\ of the value.

## Examples

``` r
bvd_kappa()
#> Coefficient: Cohen's kappa
bvd_kappa("quadratic")
#> Coefficient: weighted kappa, quadratic weights

# Weights 1, 1/3 and 0, stated as exact fractions: numerators over 3
w3 <- bvd_kappa(matrix(c(3, 1, 0, 1, 3, 1, 0, 1, 3), 3), denominator = 3)
tab3 <- matrix(c(20, 5, 1, 4, 15, 6, 2, 3, 24), 3)
bvd_value(tab3, w3)
#> [1] 0.6421471

# The probability that two ratings differ by at most one category
near <- bvd_custom(function(x, y) abs(x - y) <= 1, label = "within one category")
tab <- ms_diagnosis$winnipeg
bvd_value(tab, near)
#> [1] 0.8590604
```
