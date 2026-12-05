# The region of two dependence measures for given margins

A range answers one question at a time, for example the range of
agreement at one value of the correlation. The region of two dependence
measures shows these ranges for all values of the first measure at once.
It is the set of all pairs of values that the two measures can take
together, over all joint probability distributions with the given
margins. These pairs fill a convex polygon, which can reduce to a
segment or to a single point (`shape`). The function returns its
corners, each with a distribution that attains it.

## Usage

``` r
bvd_region(x, measures, given = NULL, at = NULL, tol = 1e-08)

# S3 method for class 'bvd_region'
print(x, digits = 4, ...)

# S3 method for class 'bvd_region'
plot(x, xlab = x$labels[1L], ylab = x$labels[2L], ...)
```

## Arguments

- x:

  A two-way table (a numeric matrix or a `table`) or the result of
  [`bvd_margins()`](https://zwulab.github.io/BVDdep/reference/bvd_margins.md).
  When nothing is held fixed through `given`, the region depends on `x`
  only through its margins. A measure in `given` without a value in `at`
  is held at the value that it has in the table `x`. If `x` is a table,
  its pair of values is returned in `reference` and marked in the plot.

- measures:

  Two measures, as a list or as a character vector of short names, for
  example `c("rho", "kappa")`. The first measure is on the horizontal
  axis.

- given:

  Optional. A measure, or a list of measures, to hold fixed besides the
  margins. The help pages call such a held measure a side condition.

- at:

  The values at which the measures of `given` are held. With `NULL` (the
  default), each measure is held at its value in the table `x`.
  Otherwise, `at` has one entry for each measure of `given`. An entry is
  a single number for an exact value, `c(lower, upper)` for an interval,
  or a value as printed, made by
  [`bvd_printed()`](https://zwulab.github.io/BVDdep/reference/bvd_printed.md).
  Either limit of an interval may be `-Inf` or `Inf`. With several
  measures, `at` is a list.

- tol:

  The numerical tolerance of the checks on every returned table.

- digits:

  Number of significant digits to print.

- ...:

  For [`plot()`](https://rdrr.io/r/graphics/plot.default.html), further
  arguments passed to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html).
  Not used by [`print()`](https://rdrr.io/r/base/print.html).

- xlab, ylab:

  Axis labels. They default to the labels of the two measures.

## Value

An object of class `bvd_region`, a list with

- `status`: `"optimal"`, `"infeasible"` (no distribution meets the side
  conditions), or `"unresolved"`;

- `shape`: `"polygon"`, `"segment"` (one measure determines the other),
  `"point"` (both measures are determined), `"empty"` (with the status
  `"infeasible"`), or `"unknown"` when the region could not be settled;

- `vertices`: a data frame with the values of the two measures at each
  corner, in counterclockwise order;

- `tables`: a list with a distribution for each corner;

- `reference`: two points for orientation. They are the table `x`
  itself, when `x` is a table, and the independence table, in which
  every cell is the product of its row and column proportions. Each
  point has a flag that says whether it meets the side conditions;

- `programs`: the number of linear programs solved;

- `tolerance` and `scales`, which state the accuracy (see Details);

- `labels`: the labels of the two measures;

- `conditions` and `margins`.

## Details

The region is for probability distributions. The contingency tables with
the given margins, that is, the tables of counts of a given number of
subjects, are a finite set of points inside it. For contingency tables,
use
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
with `given` to get the range of one measure at a value of the other,
and
[`bvd_attainable()`](https://zwulab.github.io/BVDdep/reference/bvd_attainable.md)
for the values in between.

A vertical cut through the polygon at a value of the first measure gives
the range of the second measure that
`bvd_bounds(x, second, given = first, at = value)` reports for
probability distributions.

Accuracy. `scales` holds the width of the region along each of the two
measures. The width of a measure that is constant over the tables, up to
roundoff, is reported as zero. The corners are found to within about
`tolerance` times these widths. That is, a corner that sticks out of the
returned polygon by less than that can be missed, and two corners closer
together than that are merged.

Other measures can be held fixed through `given` and `at`, as in
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md),
including at a value as printed in a report
([`bvd_printed()`](https://zwulab.github.io/BVDdep/reference/bvd_printed.md)).
Such a held measure is called a side condition. Both margins must be
known.

## Examples

``` r
tab <- ms_diagnosis$winnipeg
reg <- bvd_region(tab, c("rho", "agreement"))
reg
#> Region of (Pearson correlation of the scores, rho) and (exact agreement, P(X = Y))
#> over the probability distributions with the row and column totals of the table (149 subjects)
#> Shape: polygon with 13 corners
#>       rho agreement
#>   0.88200   0.48990
#>   0.69120   0.69130
#>   0.61490   0.73150
#>   0.23330   0.66440
#>  -0.16740   0.57050
#>  -0.35820   0.50340
#>  -0.63800   0.35570
#>  -0.73970   0.14090
#>  -0.60620   0.00000
#>  -0.07196   0.00000
#>   0.19510   0.04698
#>   0.42410   0.12750
#>   0.80570   0.32890
#> observed: (0.5895, 0.4295)
#> independence: (-1.388e-17, 0.2798)
plot(reg)
```
