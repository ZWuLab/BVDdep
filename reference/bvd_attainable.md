# Which values of a dependence measure can a contingency table take?

A contingency table, that is, a table of counts, cannot always take
every value of a dependence measure between the two bounds that
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
reports. For given margins, some values in between may be impossible.
For example, the statement "the raters could have agreed on anywhere
from 16 to 53 patients" is right only if every number in between is
attained. This function is the one to use after
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
when more than the two bounds is needed. It lists every candidate value
of the measure, that is, every value between the two bounds that
corresponds to an integer value of the statistic of the measure. For
each candidate value, it says whether some contingency table with the
given margins attains it.

## Usage

``` r
bvd_attainable(x, measure, given = NULL, at = NULL, tol = 1e-08, timeout = 60)

# S3 method for class 'bvd_attainable'
print(x, digits = 4, ...)
```

## Arguments

- x:

  A contingency table (a two-way table of counts), or the result of
  [`bvd_margins()`](https://zwulab.github.io/BVDdep/reference/bvd_margins.md)
  with margins of counts.

- measure:

  The dependence measure. It must be a measure that an integer statistic
  of the table determines. These are the measures of agreement
  (`"agreement"`, `"kappa"`, `"kappa_linear"`, `"kappa_quadratic"`, and
  a
  [`bvd_kappa()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md)
  with integer weights or with weights stated as fractions), the Pearson
  correlation `"rho"` when the scores differ by integers, Spearman's
  correlation `"spearman"`, and a
  [`bvd_custom()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md)
  measure whose function `g` takes integer values.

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

  The numerical tolerance of the checks on every table found.

- timeout:

  The time limit in seconds for each integer program. A search that runs
  out of time leaves the value `"unresolved"`.

- digits:

  Number of significant digits to print.

- ...:

  Not used.

## Value

An object of class `bvd_attainable`, a list with

- `values`: a data frame with one row per candidate value, ordered by
  the value of the measure. Its columns are `stat`, the integer
  statistic (for example, the number of agreeing subjects); `value`, the
  value of the measure; `status`, one of `"attained"`, `"not attained"`,
  and `"unresolved"`; and `on_lattice`, which is `FALSE` for a value
  that the margins alone exclude (see Details);

- `tables`: a list with one contingency table for each attained value,
  in the order of the rows of `values`, and `NULL` for the other values;

- `lattice_step`: the step of the lattice of the statistic (see
  Details);

- `label`, `stat_label`, `conditions`, `margins`, and `notes`;

- `status`, the status of the two bounds.

## Details

Every measure covered here is a fixed linear function of an integer
statistic of the table, such as the number of agreeing subjects. The
function first computes the smallest and the largest value of that
statistic. Then, for each integer in between, it asks whether a table
with the given margins and the side conditions has that value of the
statistic. The side conditions are the measures held fixed through
`given` and `at`. A value is marked `"attained"` only when such a table
has been found and checked. It is marked `"not attained"` only when no
such table exists: either the margins alone exclude the value
(`on_lattice` is `FALSE`), or the solver has proved that no table has
it. Otherwise, for example when the time limit ends a search, the value
is `"unresolved"`.

**The lattice of the margins.** On tables with fixed margins, the
statistic moves in steps. Up to a fixed offset, the statistic is the sum
over the cells of an integer weight times the count of the cell, and the
matrix of these weights is the kernel of the statistic. Any two tables
with the same margins are joined by a sequence of moves. Each move adds
one subject to two cells and takes one subject from two other cells, at
the corners of a rectangle of occupied rows and columns. A move changes
the statistic by the mixed difference of the kernel on that rectangle,
that is, the kernel at the two cells that gain a subject minus the
kernel at the two cells that lose one. Therefore, the statistic of every
table lies on the lattice through one attained value, and the step of
this lattice is the greatest common divisor of the mixed differences.
For the two weighted kappas, the step is two when every category has
subjects.

A value off the lattice is marked `on_lattice = FALSE` and
`"not attained"` without solving a program. However, a value on the
lattice need not be attained. For example, for three subjects in three
categories, with one subject in each category, the possible numbers of
agreements are 0, 1, and 3. Therefore, each value on the lattice is
still decided by a program, in which the side conditions are tested.
Note that the lattice itself is computed without the side conditions.
With one margin free, a move takes one subject of a row to another
column. The step is then the greatest common divisor of the differences
of the kernel within each occupied row.

**One margin free.** With margins from `bvd_margins(..., free = )`, the
listing is offered for agreement and for a
[`bvd_custom()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md)
measure whose `g` takes integer values and whose constants `affine` do
not depend on the margins. The reason is that the statistic of these
measures does not depend on the free margin. However, a kappa has no
single integer statistic when its chance term varies with the table. For
example, two tables with one agreement can have the kappas 0 and -1/2.
Therefore, the function stops for a kappa, and
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
gives its range.

The computing time grows with the number of candidate values on the
lattice, because the function solves one integer program for each of
them.

## Examples

``` r
# New Orleans patients of Landis and Koch (1977, Table 1)
tab <- ms_diagnosis$new_orleans
# Given the margins and the observed correlation, the number of agreeing
# patients ranges from 16 to 53, but five values in between are impossible
bvd_attainable(tab, "agreement", given = "rho")
#> Attainable values of exact agreement, P(X = Y) on tables of counts (69 subjects)
#> Held fixed: the row and column totals
#>             Pearson correlation of the scores, rho = 0.651507, its
#>               value in the table given (sum of the products of the two
#>               scores: 536); scores 1, 2, 3, 4
#> number of agreeing subjects from 16 to 53: 33 of 38 whole numbers are attained
#> exact agreement, P(X = Y) from 0.2319 to 0.7681
#> not attained: 17, 18, 20, 23, 26
```
