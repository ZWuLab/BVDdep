# The attainable range of a dependence measure for given margins

Computes the smallest and the largest value that a dependence measure
can take over all two-way tables with the given margins, with a table
that attains each bound. One or more other measures can be held fixed as
well: at the value in the table, at a stated value, within an interval,
or at a value as printed in a report. The function then answers the
question: given the margins and the reported numbers, what can this
measure still be? When only one margin is known, see the section "One
known margin".

## Usage

``` r
bvd_bounds(
  x,
  measure,
  given = NULL,
  at = NULL,
  tables = c("auto", "probability", "count"),
  tol = 1e-08,
  timeout = 60,
  node_limit = 1e+05
)

# S3 method for class 'bvd_bounds'
print(x, digits = 4, ...)
```

## Arguments

- x:

  A two-way table (a numeric matrix or a `table`) or the result of
  [`bvd_margins()`](https://zwulab.github.io/BVDdep/reference/bvd_margins.md).
  When nothing else is held fixed, the bounds depend on `x` only through
  its margins. However, a measure in `given` without a value in `at` is
  held at the value that it has in the table `x`, so then the table
  matters as well. If `x` is a table, the value of the measure in it is
  reported as the observed value.

- measure:

  The measure to bound, given by a short name or by an object. The short
  names are `"agreement"`, `"kappa"`, `"kappa_linear"`,
  `"kappa_quadratic"`, `"rho"`, `"spearman"`, `"tau_a"`, and `"tau_b"`.
  An object is made by
  [`bvd_kappa()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md),
  [`bvd_rho()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md),
  [`bvd_spearman()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md),
  [`bvd_agreement()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md),
  [`bvd_custom()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md),
  or
  [`bvd_tau()`](https://zwulab.github.io/BVDdep/reference/bvd_tau.md).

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

- tables:

  Which kind of table to answer for. With `"auto"` (the default), the
  function always answers for probability distributions. When the
  margins are counts, it also answers for contingency tables, that is,
  for tables of counts of the `n` subjects. `"probability"` and
  `"count"` give one of the two answers only. For Kendall's tau with a
  measure held fixed, the answer for contingency tables is not always
  offered (see the section on Kendall's tau).

- tol:

  The numerical tolerance of the checks on every returned table. For
  Kendall's tau computed by the branch-and-bound algorithm, it is also
  the gap at which an end of the range is settled, in the units of the
  measure asked for (see the section on Kendall's tau).

- timeout:

  The time limit in seconds for each integer program. A search that runs
  out of time is reported as unresolved, never as a bound. For Kendall's
  tau computed by the branch-and-bound algorithm, it is the time limit
  for each end, and an end that reaches it has the status
  `"time_limit"`, with the two bounds found so far. For Kendall's tau,
  `timeout` must be one positive number (`Inf` for no limit).

- node_limit:

  Only for Kendall's tau computed by the branch-and-bound algorithm: the
  largest number of nodes for each end, one integer of at least 1, or
  `Inf` (default 100000). An end that reaches it has the status
  `"node_limit"`, with the two bounds found so far. Only that algorithm
  uses the argument.

- digits:

  Number of significant digits to print.

- ...:

  Not used.

## Value

An object of class `bvd_bounds`, a list with

- `probability`: the result for probability distributions, a list with
  `status` (one for the `lower` and one for the `upper` bound), the two
  bounds `lower` and `upper`, and a distribution that attains each
  bound, `table_lower` and `table_upper`;

- `count`: the same for contingency tables of the `n` subjects, when the
  margins are counts. Its tables hold counts. Where the measure has an
  integer statistic, such as the number of agreeing subjects,
  `stat_lower` and `stat_upper` give the smallest and the largest value
  of that statistic. For a measure that falls as its statistic rises,
  such as a weighted kappa with its total distance, the largest value of
  the statistic goes with the lower bound. In both parts, `held_lower`
  and `held_upper` give the values of the held measures in the two
  tables returned;

- `observed`: the value of the measure in the table `x`, if `x` is a
  table;

- `frechet`: the values of the measure at the two Frechet tables;

- `conditions`: the side conditions as requested and as imposed. For
  contingency tables, the field `imposed_stat` gives the integer values
  of the statistic that an interval allows, and `imposed_band` gives the
  band used for a measure without an integer statistic (see below).
  `exact` says whether the contingency tables admitted were decided in
  integers (`NA` when no contingency tables were computed). `held_count`
  gives the value of the held measure in the two contingency tables
  returned;

- `margins`: the margins object, and `label`: the name of the measure.

For Kendall's tau, the result also has `method`, which is `"frechet"`,
`"linear"`, or `"branch_and_bound"` (see the section on Kendall's tau).
Each part has `outer_lower` and `outer_upper`, the outer bounds of the
two ends of the range. A part computed by the branch-and-bound algorithm
also has `search`, a data frame with one row for each end (see the
section on Kendall's tau).

## Probability distributions and contingency tables

The result answers for two kinds of table, in two parts.

*Probability distributions.* This part gives the range over all joint
distributions with the given margins. It is the answer to use for a
population, or for the design of a simulation.

*Contingency tables*, printed as "Tables of counts". This part gives the
range over all contingency tables with the given margins, that is, what
a study of the same `n` subjects with the same margins could have
produced. This range lies inside the first one and can be strictly
narrower. The one exception is a held measure that is imposed within a
band on contingency tables (see the next section), which can admit a
table that the exact condition excludes. Both bounds of the range are
attained, but the values between them need not all be attained.
[`bvd_attainable()`](https://zwulab.github.io/BVDdep/reference/bvd_attainable.md)
lists which values are.

## Measures held fixed on contingency tables

A contingency table can take only certain values of a measure.
Therefore, on contingency tables, a side condition is imposed on an
integer statistic that determines the held measure, such as the number
of agreeing subjects. Such a statistic exists for agreement, for the
correlations of integer scores (or of scores that differ by integers),
and for a user-defined measure with an integer `g`. It also exists for a
kappa with the built-in weights, with integer weights, with weights
whose disagreements are integer multiples of one common unit, or with
weights stated as fractions, as
[`bvd_kappa()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md)
describes. The sums of the statistic over the subjects must stay below
\\2^{53}\\, so that double precision holds them exactly.

For a measure with an integer statistic, a side condition can be stated
in three ways, and on contingency tables the three are not the same.

- *At the observed value* (`at = NULL`). The measure is held at exactly
  the value that it has in the table `x`.

- *At a stated value* (`at = 0.59`). The measure is held at that number.
  However, a rounded number such as 0.59 is usually a value that no
  contingency table has. The part for contingency tables is then
  `infeasible`. When the number does not correspond to an integer value
  of the statistic, a note names the two nearest integer values of the
  statistic and the values of the measure that they give.

- *In an interval* (`at = c(0.585, 0.595)`). The measure lies between
  the two limits, both included. This is the way to enter a value that
  is reported after rounding. A value as printed
  (`at = bvd_printed("0.59")`) is such an interval: the measure lies
  within half a unit of the last printed digit, both limits included.

Any other held measure has no integer statistic. On a contingency table,
it is then held within `tol` of the request, in the units of the
measure, and `conditions` records that band. The answer for probability
distributions never uses such a band. Therefore, in a borderline case,
the two parts can answer slightly different questions.

Each condition records `exact`. It is `TRUE` when the contingency tables
admitted were decided in integers without any allowance. This is the
case for a measure with an integer statistic held at its value in the
table. It is also the case for a printed value of agreement, or of a
kappa whose disagreement weights, as stored, are integer multiples of
one common unit, or whose weights are stated as fractions (argument
`denominator`), as
[`bvd_kappa()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md)
describes. With both margins fixed, kappa is \\(E - nS)/E\\. Here \\S =
\sum\_{ij} d\_{ij} N\_{ij}\\ is the disagreement total of the table
\\N\\, with integer disagreement weights \\d\_{ij}\\, and \\E =
\sum\_{ij} d\_{ij} r_i c_j\\ is computed from the margins of counts
\\r\\ and \\c\\. For \\E \> 0\\, a printed limit \\L/D\\ is compared as
\\D(E - nS) \ge LE\\, and for \\E \< 0\\ the inequality is reversed.
This comparison needs its cross-products, such as \\E (D - L)\\ and \\n
D\\, to stay below \\2^{52}\\. The cross-products grow with the digits
of the printed value and with the number of subjects. When they do not
fit, the printed interval is held as a limit given as a number, and
`exact` is `FALSE`, even for weights stated as fractions.

`exact` is also `FALSE` when a limit given as a number was converted to
the statistic in double precision, with an allowance for roundoff of
about \\10^{-14}\\ in relative terms. It is `FALSE` as well when a
measure without an integer statistic was held within the band `tol`. For
a condition that is not exact, a returned table can lie just outside the
interval requested, by at most that allowance or band. A caller who
needs the literal interval compares `held_count` with it.

## One known margin

When only one margin is known,
[`bvd_margins()`](https://zwulab.github.io/BVDdep/reference/bvd_margins.md)
takes it with `free = "column"` (the row margin is known) or
`free = "row"` (the column margin is known). The other margin is
whatever the table gives. The table is square, with the categories of
the known margin. This function then computes the range over all tables
with the known margin.

The measures offered are exact agreement, a user-defined measure whose
`affine` constants do not depend on the margins, and Cohen's kappa or a
weighted kappa. Each of them can be the measure to bound or a held one.
A kappa needs \\\sum_i p_i (1 - w\_{ij}) \> 0\\ for every column \\j\\,
where \\p\\ is the known margin, so that its chance term is positive on
every table. This condition holds for weights with \\w\_{ii} = 1\\ and
\\0 \le w\_{ij} \< 1\\ off the diagonal when \\p\\ has at least two
positive categories. When the condition fails, the call stops with a
message. The correlations are not offered, because the variance of the
free margin changes with the table, and so do its midranks for
Spearman's correlation.

With one margin free, a held kappa becomes two linear conditions. The
range of a linear measure is a linear program for probability
distributions and an integer program for contingency tables. However, a
kappa as the measure to bound is a ratio of two linear functions of the
table. For probability distributions, it is solved as one linear
program, after a change of variables that divides the table by its
chance term. For contingency tables, it is solved by a sequence of
integer programs. Starting from a table that meets the conditions, each
program looks for a table with a larger (or a smaller) kappa than the
best one so far. The sequence stops when a program proves, in integers,
that no such table exists.

This sequence needs disagreement weights that are integer multiples of
one common unit, or weights stated as fractions, as
[`bvd_kappa()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md)
describes. It also needs counts small enough for every number of the
iteration to be exact in double precision. Otherwise, the bounds for
contingency tables are unresolved, with a note that says which of the
two conditions failed. With weights stated as fractions, numbers that
are too large stop the call with a message instead. One `timeout` covers
all the programs of one bound. The change of variables is that of
Charnes and Cooper (1962) for a ratio of two linear functions, and the
sequence of programs is the iteration of Dinkelbach (1967) for a ratio.

The result has the fields described under Value. In addition, each
returned table has its own totals of the free margin, which `free_lower`
and `free_upper` give. The comparison with the Frechet tables is not
made (`frechet` is `NULL`), and `observed` is `NULL`, since there is no
table.

## Status

Each bound has a status.

- `"optimal"`: the bound is attained by the table returned, which has
  passed the checks of its margins and of every held measure.

- `"infeasible"`: no table has these margins and meets the side
  conditions.

- `"unresolved"`: the package could not settle the bound, and no bound
  is reported. For example, the solver reached the time limit, or a
  category is too rare or the scores are too uneven for its arithmetic.

The statuses come from computations in double precision, within the
tolerances described in this section, and not from exact arithmetic.

A side condition that cannot be held in double precision, to the
accuracy that the solver needs or to the tolerance of the condition,
also leaves the bound `"unresolved"`, with a note. This happens, for
example, with a user-defined measure whose `g` has values of very
different sizes, or whose values are too large for the tolerance `tol`.
The note asks to rescale or recenter `g`. A user-defined measure whose
smallest value of `g` and slope are so small that their product leaves
the normal range of double precision stops the call with a message.

The tests of the package cover two configurations with a rare category:
a two by two table whose margins put \\10^{-12}\\ of the total in one
category, for the correlation, and the Frechet tables with a category of
\\10^{-11}\\. There, the result is either a checked bound or the status
`"unresolved"`.

A bound that is reported does not depend on the origin or the unit of
the scores, or of a user-defined `g`. However, a `g` whose values share
a very large offset can leave the bounds `"unresolved"`, as described
above.

A held measure is imposed within a tolerance that is relative to the
size of its value: the table returned is checked to hold it within about
`tol` times the larger of one and the absolute value held. The bounds
for probability distributions are accurate to about `tol` for the
problem stated in that way. Note what this means for a held measure
whose changes over the tables are smaller than that tolerance, for
example a user-defined measure with a very large constant part and a
very small slope. Such a condition hardly restricts the tables, and the
bounds can then differ by much more than `tol` from those of the
condition taken exactly. Writing the measure without its constant part,
or a smaller `tol`, restores the condition.

The ends of the range of Kendall's tau computed by the branch-and-bound
algorithm have statuses of their own, which the next section describes.
The status `"optimal"` is never used for them.

## Kendall's tau

Kendall's tau
([`bvd_tau()`](https://zwulab.github.io/BVDdep/reference/bvd_tau.md)) is
quadratic in the joint distribution once the margins are given, not
linear. Its range is computed in one of three ways, which the field
`method` names.

- `"frechet"`, when nothing is held. The two ends of the range are the
  values of tau at the two Frechet tables (Tchen 1980): the lower table
  gives the lower end, and the upper table gives the upper end. For
  margins of counts, these are contingency tables, so the ends for
  contingency tables and for probability distributions are the same. The
  status is `"optimal"`, or `"unresolved"` when a Frechet table does not
  pass the checks, which can happen with a very rare category.

- `"linear"`, when something is held and one variable has at most two
  categories with a positive total. Then, at fixed margins, the
  numerator of tau is linear, \\T(P) = 2 \sum\_{ij} f_i h_j P\_{ij}\\,
  with \\f_i = \Pr(X \< i) - \Pr(X \> i)\\ and \\h_j = \Pr(Y \< j) -
  \Pr(Y \> j)\\. The linear programs (for probability distributions) and
  the integer programs (for contingency tables) of the other measures
  then give the ends, with their statuses.

- `"branch_and_bound"`, when something is held and both variables have
  at least three categories with a positive total. This method is for
  probability distributions only, and the following paragraphs describe
  it.

The branch-and-bound algorithm is a method of deterministic global
optimization (Horst and Tuy 1996). On the changes of a table that keep
its margins, the numerator \\T\\ is written as a linear part plus a sum
of squares of coordinates \\y_k\\, with weights \\\lambda_k\\ of both
signs. These weights are the eigenvalues of the quadratic form. A node
of the search is a box of intervals for the coordinates whose squares
make the problem nonconvex. At each node, a linear program replaces each
such square by its secant over the interval, and each other square by
tangents. These secants and tangents are the convex relaxations of
McCormick (1976). The optimal value of the program bounds tau over the
node.

Each end has an inner and an outer bound. The inner bound is the value
of tau at the best table found that passes the checks of the margins and
of every held measure in its own units. The search stops when the gap
between the two bounds is at most `tol`, in the units of the measure
asked for. It also stops at `timeout` seconds or at `node_limit` nodes
for the end. For tau-b, the search works in \\T\\, with the gap `tol`
times \\\sqrt{d_X d_Y}\\.

With the branch-and-bound algorithm, `lower` and `upper` are the values
at the two tables returned, that is, the inner bounds. `outer_lower` and
`outer_upper` are the outer bounds. So the lower end lies between
`outer_lower` and `lower`, and the upper end lies between `upper` and
`outer_upper`. However, these bounds are computed in floating point, and
they are not a proof. The solver meets each constraint only to about
\\10^{-9}\\. Therefore, a table returned can miss a held limit by that
much, and a bound can miss the end by a few times as much.

The field `search` gives, for each end, its `status`, the `inner` and
the `outer` bound, the `gap` between them (in the units of the measure),
the largest `violation` of a constraint by the table returned (in the
units of the program, see
[`bvd_tau()`](https://zwulab.github.io/BVDdep/reference/bvd_tau.md)),
the number of `nodes`, the `seconds`, and the number of candidate tables
`rejected` by the checks. The status of an end is one of the following.

- `"gap_met"`: the gap is at most `tol`.

- `"time_limit"` or `"node_limit"`: the search stopped at a limit first.
  The bounds found so far are reported, or `NA` when there are none.

- `"infeasible"`: no distribution meets the side conditions.

- `"unresolved"`: a linear program failed, or no table passed the
  checks.

For tau-b, both ends are also `"unresolved"`, with a note and no bounds,
when a variable is constant up to the tolerance. This is the case when
the probability that two draws of one margin differ is at most \\200
(4\\\mathrm{tol} + 10^{-9})\\. Then a distribution within the allowances
of the checks can have a tau-b that differs from the end by much more
than `tol` (see
[`bvd_tau()`](https://zwulab.github.io/BVDdep/reference/bvd_tau.md)).
This rule also applies to tau-b for probability distributions in the
case `"linear"`. It does not apply when nothing is held, where the
Frechet tables have the margins without an allowance, nor to contingency
tables.

With the default `tol = 1e-8`, the gap is about ten times the
feasibility tolerance of the solver, which is close to the accuracy that
the solver allows. A larger `tol`, such as `1e-6`, settles larger tables
faster. It also loosens the checks of the tables returned to the same
tolerance.

For contingency tables with a side condition, the range of tau is
computed only by the integer programs of the case `"linear"`. When both
variables have three or more categories, the part for contingency tables
is not computed (`count` is `NULL`), and a note says so. With
`tables = "count"`, the call stops. Tau cannot be held fixed, and it is
not offered with one margin free.

## References

Charnes, A. and Cooper, W. W. (1962). Programming with linear fractional
functionals. *Naval Research Logistics Quarterly*, 9(3-4), 181-186.

Cohen, J. (1960). A coefficient of agreement for nominal scales.
*Educational and Psychological Measurement*, 20(1), 37-46.

Dinkelbach, W. (1967). On nonlinear fractional programming. *Management
Science*, 13(7), 492-498.

Horst, R. and Tuy, H. (1996). *Global Optimization: Deterministic
Approaches*, 3rd edition. Springer.

Landis, J. R. and Koch, G. G. (1977). The measurement of observer
agreement for categorical data. *Biometrics*, 33(1), 159-174.

McCormick, G. P. (1976). Computability of global solutions to factorable
nonconvex programs: Part I. Convex underestimating problems.
*Mathematical Programming*, 10(1), 147-175.

Tchen, A. H. (1980). Inequalities for distributions with given
marginals. *The Annals of Probability*, 8(4), 814-827.

## Examples

``` r
# Two neurologists classify 149 patients into four diagnostic classes
# (Landis and Koch, 1977, Table 1, Winnipeg patients)
tab <- ms_diagnosis$winnipeg

# What values of kappa do the two margins allow?
bvd_bounds(tab, "kappa")
#> Bounds of Cohen's kappa
#> Held fixed: the row and column totals (a table of counts, 149 subjects)
#> In the table given: 0.2079 (number of agreeing subjects: 64)
#> Tables of counts (149 subjects): -0.3884 to 0.6273
#>     number of agreeing subjects: 0 to 109
#>     both ends are attained by a table; bvd_attainable() lists the values in between
#> Probability distributions:      -0.3884 to 0.6273
#>     average number of agreeing subjects in samples of 149: 0 to 109
#> The two Frechet tables (the most discordant and the most concordant
#>     with these totals) give -0.1927 and 0.2918; neither attains an end.

# On how many patients could the two have agreed, given the margins and
# the observed correlation of their ratings?
bvd_bounds(tab, "agreement", given = "rho")
#> Bounds of exact agreement, P(X = Y)
#> Held fixed: the row and column totals (a table of counts, 149 subjects)
#>             Pearson correlation of the scores, rho = 0.589456, its
#>               value in the table given (sum of the products of the two
#>               scores: 675); scores 1, 2, 3, 4
#> In the table given: 0.4295 (number of agreeing subjects: 64)
#> Tables of counts (149 subjects): 0.2148 to 0.7181
#>     number of agreeing subjects: 32 to 107
#>     both ends are attained by a table; bvd_attainable() lists the values in between
#> Probability distributions:      0.2148 to 0.7271
#>     average number of agreeing subjects in samples of 149: 32 to 108.33
#> The two Frechet tables (the most discordant and the most concordant
#>     with these totals) give 0.1409 and 0.4899; neither has what is held
#>     fixed.

# The same when the correlation is known only as "0.59", rounded
bvd_bounds(tab, "agreement", given = "rho", at = c(0.585, 0.595))
#> Bounds of exact agreement, P(X = Y)
#> Held fixed: the row and column totals (a table of counts, 149 subjects)
#>             Pearson correlation of the scores, rho between 0.585 and
#>               0.595 (for tables of counts, sum of the products of the
#>               two scores from 675 to 675); scores 1, 2, 3, 4
#> In the table given: 0.4295 (number of agreeing subjects: 64)
#> Tables of counts (149 subjects): 0.2148 to 0.7181
#>     number of agreeing subjects: 32 to 107
#>     both ends are attained by a table; bvd_attainable() lists the values in between
#> Probability distributions:      0.2124 to 0.728
#>     average number of agreeing subjects in samples of 149: 31.65 to 108.48
#> The two Frechet tables (the most discordant and the most concordant
#>     with these totals) give 0.1409 and 0.4899; neither has what is held
#>     fixed.

# Kappa printed as 0.208, and only the first neurologist's margin known
m <- bvd_margins(c(44, 47, 35, 23), free = "column")
bvd_bounds(m, "agreement", given = "kappa", at = bvd_printed("0.208"))
#> Bounds of exact agreement, P(X = Y)
#> Held fixed: the row totals (a table of counts, 149 subjects); the column totals are free
#>             Cohen's kappa between 0.2075 and 0.2085, printed as "0.208"
#> Tables of counts (149 subjects): 0.3423 to 0.4497
#>     number of agreeing subjects: 51 to 67
#>     both ends are attained by a table; bvd_attainable() lists the values in between
#>     column totals of the two tables: 0, 0, 28, 121 (lower end); 26, 117, 0, 6 (upper end)
#> Probability distributions:      0.3418 to 0.4559
#>     column totals of the two tables: 0, 0, 0.1874, 0.8126 (lower end); 0.1405, 0.8595, 0, 0 (upper end)

# Kendall's tau-b of the Winnipeg table: the margins alone, then with the
# correlation held at its value printed to two decimals
bvd_bounds(tab, "tau_b")
#> Bounds of Kendall's tau-b
#> Held fixed: the row and column totals (a table of counts, 149 subjects)
#> In the table given: 0.5246
#> Tables of counts (149 subjects): -0.7455 to 0.8334
#>     both ends are attained by a table; not every value in between need be
#> Probability distributions:      -0.7455 to 0.8334
#> The two Frechet tables (the most discordant and the most concordant
#>     with these totals) give -0.7455 and 0.8334; they attain the lower
#>     and the upper end.
bvd_bounds(tab, "tau_b", given = "rho", at = bvd_printed("0.59"),
           tables = "probability", tol = 1e-6)
#> Bounds of Kendall's tau-b
#> Held fixed: the row and column totals (a table of counts, 149 subjects)
#>             Pearson correlation of the scores, rho between 0.585 and
#>               0.595, printed as "0.59"; scores 1, 2, 3, 4
#> In the table given: 0.5246
#> Probability distributions:      0.2953 to 0.6643 (outer bounds, branch and bound)
#>     lower end: outer bound 0.2953, inner bound 0.2953 (at the table returned), gap 9.6e-07, gap_met, 21 nodes
#>     upper end: outer bound 0.6643, inner bound 0.6643 (at the table returned), gap 9.7e-07, gap_met, 19 nodes
#>     These are computed bounds, not a proof: each end lies between its
#>     two bounds only up to the tolerances of the solver, which works in
#>     floating point.
#> The two Frechet tables (the most discordant and the most concordant
#>     with these totals) give -0.7455 and 0.8334.
```
