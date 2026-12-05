# Construct a table with chosen values of dependence measures

The design of a simulation of two discrete variables needs a joint
distribution with chosen margins and chosen values of some dependence
measures, for example a kappa and a correlation. This design is the main
use of `bvd_table()`. It constructs a two-way table that has the given
margins and the chosen values, or it reports that no such table exists
or that it could not settle the question. The chosen values are called
the targets. Then
[`bvd_sample()`](https://zwulab.github.io/BVDdep/reference/bvd_sample.md)
draws data from the joint distribution.

## Usage

``` r
bvd_table(
  x,
  measures,
  values,
  tables = c("auto", "probability", "count"),
  tol = 1e-08,
  timeout = 60
)

# S3 method for class 'bvd_table'
print(x, digits = 4, ...)
```

## Arguments

- x:

  A two-way table (a numeric matrix or a `table`) or the result of
  [`bvd_margins()`](https://zwulab.github.io/BVDdep/reference/bvd_margins.md).
  Only its margins are used.

- measures:

  A measure, or a list of measures, whose values are chosen.

- values:

  The values that the measures must take, that is, the targets. Each
  measure has one entry. The entry is a single number for an exact
  value, `c(lower, upper)` for an interval, or a value as printed in a
  report, made by
  [`bvd_printed()`](https://zwulab.github.io/BVDdep/reference/bvd_printed.md).
  With several measures, `values` is a list, or a numeric vector with
  one number for each measure.

- tables:

  Which kind of table to construct. `"auto"` (the default) returns a
  contingency table, that is, a table of counts, when the margins are
  counts. Otherwise, it returns a probability distribution.

- tol:

  The numerical tolerance of the checks on the table returned. A target
  is met within the tolerances that
  [`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
  describes for a held measure.

- timeout:

  The time limit in seconds for the integer program of a contingency
  table. A search that runs out of time is reported as `"unresolved"`.

- digits:

  Number of significant digits to print.

- ...:

  Not used.

## Value

An object of class `bvd_table`, a list with

- `status`: `"optimal"` when a table was found, `"infeasible"` when none
  exists, and `"unresolved"` when the package could not settle the
  question;

- `table`: the table, in probabilities or in counts. It is `NULL` unless
  `status` is `"optimal"`;

- `values`: the values of the measures in that table. For a contingency
  table, they are computed from its counts;

- `independence_weight`: for a probability distribution, the weight
  explained under "Which distribution is returned";

- `type`, `targets`, `notes` and `margins`.

## Which distribution is returned

Usually many distributions meet the targets, so the function needs a
rule to choose one. It returns a distribution that is as close to
independence as the targets allow, in the following sense. The
distribution contains the largest possible multiple \\\lambda\\ of the
independence table \\p_i q_j\\, that is, of the table in which every
cell is the product of its row and column proportions. The number
\\\lambda\\ is returned as `independence_weight`.

Two things follow. First, every cell is at least \\\lambda p_i q_j\\.
Therefore, when \\\lambda \> 0\\, no cell is empty unless its row or its
column has a zero total, which is what simulated data should usually
look like. When the targets lie on the boundary of what the margins
allow, \\\lambda\\ is usually zero, and some cells can be empty.

Second, there is a simple way to think of drawing from the distribution.
With probability \\\lambda\\, the two variables are drawn independently.
Otherwise, the pair is drawn from a second, more extreme table with the
same margins. This is a description of how to sample. It does not mean
that a fraction \\\lambda\\ of real subjects behaves independently.

The weight \\\lambda\\ is unique. However, the distribution need not be
unique. Several distributions can share the largest weight, and the
function returns one of them.

## Contingency tables

For margins of counts, the function returns one contingency table that
meets the targets, if there is one. It is generally one of many. A
target for a measure without an integer statistic is met within `tol`,
as
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
describes for a held measure. Note that a contingency table can take
only certain values of a measure. Therefore, a target for a contingency
table is best given as an interval, not as a rounded number (see
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)).

## Examples

``` r
# A distribution on four categories with kappa 0.4 and correlation 0.6
m <- bvd_margins(c(0.30, 0.32, 0.23, 0.15), c(0.56, 0.25, 0.07, 0.12))
tb <- bvd_table(m, list("kappa", "rho"), c(0.4, 0.6))
tb
#> A probability distribution with the given row and column totals and
#>     Cohen's kappa = 0.4, a stated value
#>     Pearson correlation of the scores, rho = 0.6, a stated value;
#>       scores 1, 2, 3, 4
#>        [,1]   [,2]   [,3]   [,4]
#> [1,] 0.2718 0.0160 0.0045 0.0077
#> [2,] 0.1427 0.1643 0.0048 0.0082
#> [3,] 0.1275 0.0617 0.0349 0.0059
#> [4,] 0.0179 0.0080 0.0258 0.0982
#> values attained: kappa = 0.4, rho = 0.6
#> independence weight: 0.2135 (the share of the independence table in
#>     this distribution, the largest possible; other distributions may
#>     share it)
set.seed(1)
head(bvd_sample(200, tb))
#>   x y
#> 1 2 4
#> 2 2 1
#> 3 1 1
#> 4 2 1
#> 5 2 1
#> 6 1 1

# A target that the margins do not allow: the status is "infeasible"
bvd_table(m, "kappa", 0.9)$status
#> [1] "infeasible"
```
