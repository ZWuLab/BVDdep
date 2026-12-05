# The value of a measure on a table

Computes the value of a dependence measure of agreement or association
on a two-way table. The table can be a contingency table, that is, a
table of counts, or a table of probabilities.

## Usage

``` r
bvd_value(x, measure)
```

## Arguments

- x:

  A two-way table (a numeric matrix or a `table`), or the result of
  [`bvd_margins()`](https://zwulab.github.io/BVDdep/reference/bvd_margins.md)
  called on a table.

- measure:

  The measure, given by a short name or by an object. The short names
  are `"agreement"`, `"kappa"`, `"kappa_linear"`, `"kappa_quadratic"`,
  `"rho"`, `"spearman"`, `"tau_a"`, and `"tau_b"`. An object is made by
  [`bvd_kappa()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md),
  [`bvd_rho()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md),
  [`bvd_spearman()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md),
  [`bvd_agreement()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md),
  [`bvd_custom()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md),
  or
  [`bvd_tau()`](https://zwulab.github.io/BVDdep/reference/bvd_tau.md).

## Value

A single number.

## Details

The formulas are in
[bvd_measures](https://zwulab.github.io/BVDdep/reference/bvd_measures.md)
and, for Kendall's tau, in
[`bvd_tau()`](https://zwulab.github.io/BVDdep/reference/bvd_tau.md).
Kappa is not defined when the expected agreement is one. The two
correlations and tau-b are not defined when all subjects of one variable
fall in a single category. In these cases, the function stops with an
error. For a contingency table, Kendall's tau-a is computed with the two
subjects drawn with replacement, as
[`bvd_tau()`](https://zwulab.github.io/BVDdep/reference/bvd_tau.md)
explains.

Kappa on a contingency table is computed from integers when its
disagreement weights are integers, one positive number times integers,
or stated as fractions
([`bvd_kappa()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md)).
The value is then \\(E - nS)/E\\, where \\S\\ is the total disagreement
over the subjects and \\E\\ is computed in the same way from the margins
of the table, and the only rounding is the final division. This requires
the sums of the absolute terms of \\E\\ and of \\nS\\, and their total,
to stay below \\2^{53}\\ after the table is divided by the greatest
common divisor of its counts. In this computation, kappa is undefined
precisely when \\E = 0\\. When these sums do not fit, the positive and
the negative terms of \\S\\ are added separately, and kappa still comes
from integers when the two subtotals stay below \\2^{53}\\. Otherwise,
and for a table of probabilities, kappa is computed in double precision.
Note that the disagreement weights can have both signs, when some
weights are above 1 and others below. If the chance disagreement of such
a kappa cancels in double precision, or if the value for a very large
table of counts cannot be computed to \\10^{-9}\\ of it, the function
stops with a message
([`bvd_kappa()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md)).

For a user-defined measure, the value is computed from `g` and
\\\alpha\\ as given, with the rounding errors of the sum carried along
([`bvd_custom()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md)).
The function stops with a message when the kernel or the slope is so
small or so large that their products with the probabilities leave the
normal range of double precision. The message asks for a rescaled
kernel.

## Examples

``` r
tab <- ms_diagnosis$winnipeg
bvd_value(tab, "kappa")
#> [1] 0.2079425
bvd_value(tab, "rho")
#> [1] 0.5894564
bvd_value(tab, "spearman")
#> [1] 0.5906699
bvd_value(tab, "tau_b")
#> [1] 0.5246192
```
