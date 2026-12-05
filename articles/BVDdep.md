# BVDdep: attainable values of dependence measures for two discrete variables

## The question, and the answer in one call

Consider the problem in which two raters classify the same subjects.
Their report gives the margins of a two-way table (the row totals and
the column totals, that is, the counts each rater put into each
category) and one dependence measure, say, a Cohen’s kappa of 0.21. This
value is often interpreted against the whole scale of Cohen’s kappa,
from $`-1`$ to 1. However, for given margins, Cohen’s kappa is usually
confined to a much shorter range. Interpreting the value 0.21 (big or
small?) depends on this attainable range.

Another question goes in the opposite direction. When we simulate two
discrete variables with chosen margins and chosen values of some
measures, e.g., a chosen correlation, how do we get a joint distribution
that satisfies these requirements?

BVDdep computes what the margins leave open. That is, with the margins
held fixed, it gives the exact range of a measure. It also allows us to
control one or more other measures, that is, to hold them at given
values. Each bound of a range comes with a table that attains it. For
the second question, it constructs a joint distribution with the chosen
values, or reports that none exists. In both questions, the margins are
taken as known exactly. Note that the resulting ranges describe which
tables are possible; they are not confidence intervals, and they are not
about sampling variability.

For example, Landis and Koch (1977) report a study in which two
neurologists classified 149 patients from Winnipeg into four diagnostic
classes. They agreed on 64 patients, and kappa is 0.21. With their
margins, kappa could not have been below -0.39 or above 0.63, so the
value 0.21 lies in the upper half of its attainable range. Suppose that
a report also gives the correlation of the two ratings, 0.59, with the
four classes scored 1 to 4. If this correlation is held fixed as well,
the two neurologists could still have agreed on as few as 32 or as many
as 107 of the 149 patients, as the following call shows. We use these
data in all the examples below.

``` r

library(BVDdep)
tab <- ms_diagnosis$winnipeg          # rows: one neurologist, columns: the other
bvd_bounds(tab,                       # the table; its row and column totals are held fixed
           "agreement",               # the measure to bound
           given = "rho")             # a second measure, held at its value in the table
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
```

The result has two parts, because the table holds counts. The part
“Tables of counts” is for contingency tables, that is, tables of
integers for the same 149 subjects. This part says what a study with the
same number of subjects and the same margins could have produced, and it
is the part to quote about a published table. The part “Probability
distributions” is for joint distributions, e.g., for a population or for
the design of a simulation. A joint distribution is not restricted to
integers, so its range can be slightly wider. Its line on the average
number of agreeing subjects gives the same range multiplied by the
number of subjects. The last lines of the output compare the bounds with
the two Frechet tables, which Section 1 explains.

Why are these bounds exact? With the margins fixed, every measure of the
package except Kendall’s tau is linear in the cells of the table.
Therefore, each bound is the optimal value of a linear program, or of an
integer program for contingency tables, and the package checks every
table that it returns (Appendix B). Kendall’s tau needs its own method
(Section 7).

The rest of this vignette goes through the input, the five computations
(Sections 1 to 5, of which Section 5 answers the question on
simulation), the case of one known margin, Kendall’s tau, and how to
read the results. The appendices give the formulas and the method, which
Zhang and Wu (2026) describe in full.

## The input: a table or two margins

The functions that compute on a table take the table first, with the
first variable in the rows and the second in the columns. In the example
table, the rows are the diagnoses of the New Orleans neurologist and the
columns are those of the Winnipeg neurologist, both for the Winnipeg
patients:

``` r

tab
#>                        winnipeg_neurologist
#> new_orleans_neurologist certain probable possible doubtful
#>                certain       38        5        0        1
#>                probable      33       11        3        0
#>                possible      10       14        5        6
#>                doubtful       3        7        3       10
```

When nothing else is held fixed, the bounds depend on the table only
through its two margins. Why give the whole table, then? It has two
uses. First, the value of each measure in the table is reported next to
the bounds, as the observed value. Second, a measure can be held at the
value that it has in the table. When only the margins are known,
[`bvd_margins()`](https://zwulab.github.io/BVDdep/reference/bvd_margins.md)
takes them as two vectors. For example, the following margins are close
to those of the table above, written as proportions:

``` r

m <- bvd_margins(c(0.30, 0.32, 0.23, 0.15), c(0.56, 0.25, 0.07, 0.12))
m
#> Margins (row and column totals) of a 4 by 4 table: a probability distribution
#>   first variable (rows):     0.30, 0.32, 0.23, 0.15
#>   second variable (columns): 0.56, 0.25, 0.07, 0.12
#>   scores: 1, 2, 3, 4 (rows); 1, 2, 3, 4 (columns)
```

**Counts or probabilities.** A contingency table and a probability
distribution answer different questions. Therefore, the package tells
them apart and prints which of the two it took the input to be.

- A table of integers with a total above one is taken as a contingency
  table, and the result has both parts.
- A table or a pair of margins that sums to one is taken as a
  probability distribution, and the result has the second part only.

The argument `type` of
[`bvd_margins()`](https://zwulab.github.io/BVDdep/reference/bvd_margins.md)
overrides this rule. For example, a table of percentages given as
integers looks like a table of 100 subjects, and `type = "probability"`
says that it is a distribution.

**Scores.** The Pearson correlation needs a numerical score for each
category. By default, the scores are 1, 2, 3 and so on. Other scores are
given through
[`bvd_margins()`](https://zwulab.github.io/BVDdep/reference/bvd_margins.md),
for example
`bvd_margins(tab, scores_x = c(0, 1, 3, 7), scores_y = c(0, 1, 3, 7))`.
The measures of agreement do not use the scores. Instead, they match the
categories by position: the first row with the first column, and so on.
If the rows and the columns have names, the names must agree.

**Measures.** A measure is named by a short string: `"agreement"` (the
proportion of exact agreement), `"kappa"` (the kappa of Cohen, 1960),
`"kappa_linear"` and `"kappa_quadratic"` (the weighted kappa of Cohen,
1968, with linear and with quadratic weights), and `"rho"` (the Pearson
correlation of the scores). `"spearman"` is Spearman’s correlation. The
package computes it as the Pearson correlation of the midranks of the
categories, that is, of the average rank of the subjects in each
category, so it does not use the scores. `"tau_a"` and `"tau_b"` are
Kendall’s tau (Section 7).
[`bvd_custom()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md)
defines other measures, as Appendix A shows.
[`bvd_value()`](https://zwulab.github.io/BVDdep/reference/bvd_value.md)
computes a measure on a table:

``` r

bvd_value(tab, "kappa")
#> [1] 0.2079425
bvd_value(tab, "kappa_quadratic")
#> [1] 0.5245765
```

## 1. What do the margins alone allow?

Given a table and a measure,
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
returns the smallest and the largest value of the measure over all
tables with the margins of that table.

``` r

b <- bvd_bounds(tab, "kappa")
b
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
```

Here the two parts of the answer agree: kappa lies between -0.39 and
0.63. Therefore, the observed value 0.21 should be read against this
range, not against the scale from $`-1`$ to 1. The result also gives the
table that attains each end. For example, the largest kappa is attained
by the following table, in which the two neurologists agree on 109
patients:

``` r

b$count$table_upper
#>          certain probable possible doubtful
#> certain       44        0        0        0
#> probable      10       37        0        0
#> possible      24        0       11        0
#> doubtful       6        0        0       17
```

**The Frechet tables.** The last lines of the output refer to the two
Frechet tables of the margins, which
[`bvd_frechet()`](https://zwulab.github.io/BVDdep/reference/bvd_frechet.md)
returns. One of them pairs high categories with low ones as far as the
margins allow, so it is the most discordant table. The other pairs high
categories with high ones, so it is the most concordant table. For the
correlation, these two tables always attain the bounds when nothing else
is held fixed. For kappa with three or more categories, they generally
do not, as the output shows here. A condition under which the Frechet
tables attain the bounds for all margins is superadditivity (Cambanis,
Simons and Stout, 1976; Tchen, 1980), and
[`bvd_superadditive()`](https://zwulab.github.io/BVDdep/reference/bvd_superadditive.md)
checks it:

``` r

bvd_superadditive("kappa", 4)$superadditive            # is the condition met for kappa with four categories?
#> [1] FALSE
bvd_superadditive("kappa_quadratic", 4)$superadditive  # and for quadratic kappa?
#> [1] TRUE
```

## 2. Given one reported measure, what can another be?

A report may give more than one measure, for example a kappa and a
correlation. If one of them is held at its reported value, what can the
other be? The argument `given` names the measure that is held fixed in
addition to the margins, and the argument `at` gives its value. The help
pages call such a held measure a side condition. For example, the
opening call held the correlation at its value in the table. The value
can be stated in three ways. The choice matters for contingency tables,
because a contingency table can take only certain values of a measure.

**At the observed value** (`at` left out). The measure is held at
exactly the value that it has in the table. (On contingency tables, a
measure without an integer statistic is held within the tolerance `tol`
instead. Appendix B explains this.)

**At a stated value** (`at = 0.59`). The measure is held at exactly the
stated number. However, with the scores 1 to 4, the correlation of a
contingency table is determined by the sum of the products of the two
scores over the subjects, which is an integer. We call such a sum the
integer statistic of the measure. Therefore, a rounded number such as
0.59 is usually a value that no contingency table has. In that case, the
part “Tables of counts” of the result says so, and a note names the two
nearest values of the measure at which the statistic is an integer. The
note does not say whether a contingency table with these margins has
either of them.
[`bvd_attainable()`](https://zwulab.github.io/BVDdep/reference/bvd_attainable.md)
answers that question (Section 3).

``` r

bvd_bounds(tab, "agreement", given = "rho", at = 0.59)
#> Bounds of exact agreement, P(X = Y)
#> Held fixed: the row and column totals (a table of counts, 149 subjects)
#>             Pearson correlation of the scores, rho = 0.59, a stated
#>               value; scores 1, 2, 3, 4
#> In the table given: 0.4295 (number of agreeing subjects: 64)
#> Tables of counts (149 subjects): none: no such table of counts has what is held fixed
#> Probability distributions:      0.2151 to 0.7272
#>     average number of agreeing subjects in samples of 149: 32.04 to 108.35
#> The two Frechet tables (the most discordant and the most concordant
#>     with these totals) give 0.1409 and 0.4899; neither has what is held
#>     fixed.
#> Note: No table of counts of 149 subjects has Pearson correlation of the
#>   scores, rho exactly equal to 0.59: that needs the sum of the products
#>   of the two scores to be 675.0854699, which is not a whole number. The
#>   nearest whole numbers, 675 and 676, correspond to 0.589456 and
#>   0.595816 (a table with either may or may not exist). For a rounded
#>   value, give an interval.
```

**In an interval** (`at = c(0.585, 0.595)`). The measure lies between
the two limits, both included. An interval is the way to enter a value
that is known only after rounding, and
[`bvd_printed()`](https://zwulab.github.io/BVDdep/reference/bvd_printed.md)
builds such an interval from the printed digits (Section 6).

``` r

b_int <- bvd_bounds(tab, "agreement", given = "rho", at = c(0.585, 0.595))
b_int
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
```

For contingency tables, the interval gives the same range as the opening
call, which held the correlation at its observed value. The reason is
that the sum of the products of the two scores can take only one value
in the interval, as the output shows. For probability distributions, the
range is a little wider, 0.21 to 0.73, because every correlation in the
interval is now allowed.

Several measures can be held at once, with `given = list(...)` and
`at = list(...)`. Either limit of an interval may be infinite, which
gives a one-sided condition.

A bound may not exist, or the solver may stop before it finds the bound.
Therefore, every bound has a status, which is stored in the result (for
example `b_int$count$status`). The status `"optimal"` means that the
bound has been found and that the table returned attains it, which the
package has checked. The status `"infeasible"` means that no table meets
the conditions held fixed. The status `"unresolved"` means that the
package could not settle the bound, for example because the solver
reached the time limit set by the argument `timeout`. In that case, no
bound is reported. The output shows a status only when it is not
`"optimal"`.

## 3. Which values lie in between?

For probability distributions, every value between the two bounds is
attained. For contingency tables, this is not always true.
[`bvd_attainable()`](https://zwulab.github.io/BVDdep/reference/bvd_attainable.md)
checks each candidate value, that is, each value between the two bounds
that corresponds to an integer value of the statistic of the measure.
For agreement, the candidates are the numbers of agreeing subjects. For
example, consider the 69 patients from New Orleans in the same study,
with the margins and the correlation held fixed:

``` r

at <- bvd_attainable(ms_diagnosis$new_orleans, "agreement", given = "rho")
at
#> Attainable values of exact agreement, P(X = Y) on tables of counts (69 subjects)
#> Held fixed: the row and column totals
#>             Pearson correlation of the scores, rho = 0.651507, its
#>               value in the table given (sum of the products of the two
#>               scores: 536); scores 1, 2, 3, 4
#> number of agreeing subjects from 16 to 53: 33 of 38 whole numbers are attained
#> exact agreement, P(X = Y) from 0.2319 to 0.7681
#> not attained: 17, 18, 20, 23, 26
```

So the statement “the two neurologists could have agreed on anywhere
from 16 to 53 patients” would not be quite right: 5 numbers of agreeing
patients in between, 17, 18, 20, 23, 26, are impossible. The result also
gives a table for each attained value, in `at$tables`. For the Winnipeg
patients, in contrast, every number in between is attained:

``` r

bvd_attainable(tab, "agreement", given = "rho")
#> Attainable values of exact agreement, P(X = Y) on tables of counts (149 subjects)
#> Held fixed: the row and column totals
#>             Pearson correlation of the scores, rho = 0.589456, its
#>               value in the table given (sum of the products of the two
#>               scores: 675); scores 1, 2, 3, 4
#> number of agreeing subjects from 32 to 107: 76 of 76 whole numbers are attained
#> exact agreement, P(X = Y) from 0.2148 to 0.7181
#> every whole number in between is attained
```

## 4. The region of two measures

A range answers one question at a time, for example the range of
agreement at one value of the correlation. To see these ranges for all
values of the correlation at once, we look at the pairs of values that
the two measures can take together.
[`bvd_region()`](https://zwulab.github.io/BVDdep/reference/bvd_region.md)
computes these pairs over the probability distributions with the given
margins. They fill a convex polygon, and the function returns its
corners, with a joint distribution that attains each corner.

``` r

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

![A polygon in the plane of the correlation and exact agreement, with
the observed table marked inside
it.](BVDdep_files/figure-html/region-1.png)

In the plot, the filled point is the table given. The open point is the
independence table, that is, the table in which every cell is the
product of its row and column proportions. A vertical cut through the
polygon at a value of the correlation gives the range of agreement that
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
reports for probability distributions at that value. The polygon also
shows what a single range cannot. For example, the largest agreement,
0.73, goes with a correlation of 0.61, and zero agreement is possible
only with a negative correlation.

When one measure determines the other, the region is a segment. With the
default scores, this happens for the correlation and quadratic kappa:

``` r

bvd_region(tab, c("rho", "kappa_quadratic"))$shape
#> [1] "segment"
```

## 5. A joint distribution with chosen values, for a simulation

Now consider the second question of the opening. When we simulate two
discrete variables, how do we get a joint distribution with chosen
margins and chosen values of some measures?
[`bvd_table()`](https://zwulab.github.io/BVDdep/reference/bvd_table.md)
constructs a table with the chosen margins and the chosen values, which
we call the targets, or reports that none exists. With margins of
probabilities, it returns a joint distribution.

``` r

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
```

Usually, many joint distributions meet the targets, so the function
needs a rule to choose one. It returns a distribution in which every
cell is at least $`w`$ times its value in the independence table, with
the weight $`w`$ as large as possible. This $`w`$ is the
`independence_weight`, the share of the independence table in the
distribution. Therefore, when the weight is positive, no cell is empty
unless its row or its column has a zero total, which is what simulated
data usually need. When the targets lie on the boundary of their
attainable region, the weight is usually zero, and some cells can be
empty. The weight is unique. However, several distributions may share
it, and the function returns one of them.

[`bvd_sample()`](https://zwulab.github.io/BVDdep/reference/bvd_sample.md)
draws independent pairs from the distribution:

``` r

set.seed(1)
d <- bvd_sample(200, tb)
head(d, 3)
#>   x y
#> 1 2 4
#> 2 2 1
#> 3 1 1
bvd_value(table(d$x, d$y), "kappa")
#> [1] 0.3750888
```

A sample does not reproduce the distribution exactly, so the kappa of
the sample differs from the target of 0.4. If we need a contingency
table that meets the targets themselves, we call
[`bvd_table()`](https://zwulab.github.io/BVDdep/reference/bvd_table.md)
on margins of counts, with the targets given as intervals:

``` r

bvd_table(tab, list("agreement", "rho"), list(c(0.30, 0.31), c(0.585, 0.595)))
#> A table of counts (149 subjects) with the given row and column totals and
#>     exact agreement, P(X = Y) between 0.3 and 0.31 (for tables of
#>       counts, number of agreeing subjects from 45 to 46)
#>     Pearson correlation of the scores, rho between 0.585 and 0.595 (for
#>       tables of counts, sum of the products of the two scores from 675
#>       to 675); scores 1, 2, 3, 4
#>          certain probable possible doubtful
#> certain       38        5        0        1
#> probable      39        8        0        0
#> possible       7       12        0       16
#> doubtful       0       12       11        0
#> values attained: agreement = 0.3087, rho = 0.5895
#> one of possibly several such tables
```

## 6. One known margin, and a value as printed

Often a report gives the margin of one rater only, and a measure rounded
to a few digits.

For the first case,
[`bvd_margins()`](https://zwulab.github.io/BVDdep/reference/bvd_margins.md)
takes the one known margin. With `free = "column"`, the row totals are
known and the column totals are left free. With `free = "row"`, it is
the other way round.
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
then computes over all tables with that margin, and so does
[`bvd_attainable()`](https://zwulab.github.io/BVDdep/reference/bvd_attainable.md)
for exact agreement. However, the two correlations are not available
with one margin free. The reason is that the variance of the free margin
changes with the table, and so do its midranks for Spearman’s
correlation.

For the second case,
[`bvd_printed()`](https://zwulab.github.io/BVDdep/reference/bvd_printed.md)
turns a printed value into the interval that extends half a unit of its
last digit to each side, both limits included. For example, `"0.208"`
stands for the interval from 0.2075 to 0.2085. In the following example,
only the counts of the New Orleans neurologist (the rows of the table)
are known, and kappa is printed as 0.208:

``` r

m1 <- bvd_margins(rowSums(tab), free = "column")
b1 <- bvd_bounds(m1, "agreement", given = "kappa", at = bvd_printed("0.208"))
b1
#> Bounds of exact agreement, P(X = Y)
#> Held fixed: the row totals (a table of counts, 149 subjects); the column totals are free
#>             Cohen's kappa between 0.2075 and 0.2085, printed as "0.208"
#> Tables of counts (149 subjects): 0.3423 to 0.4497
#>     number of agreeing subjects: 51 to 67
#>     both ends are attained by a table; bvd_attainable() lists the values in between
#>     column totals of the two tables: 0, 0, 28, 121 (lower end); 26, 117, 0, 6 (upper end)
#> Probability distributions:      0.3418 to 0.4559
#>     column totals of the two tables: 0, 0, 0.1874, 0.8126 (lower end); 0.1405, 0.8595, 0, 0 (upper end)
```

With both margins known (the same call with `tab` in place of `m1`),
this printed kappa allows exactly 64 agreeing patients. With only one
margin known, it allows 51 to 67. Each of the two tables at the ends has
its own column totals, which the output shows. For contingency tables,
the package compares a printed agreement or kappa with each table in
integer arithmetic whenever the numbers are small enough for it, as they
are here. Then no rounding tolerance is involved, and the result records
this: `b1$conditions[[1]]$exact` is TRUE.

## 7. Kendall’s tau

Kendall’s tau differs from the measures above, because it compares pairs
of subjects. Tau-a is the probability that two subjects drawn at random
are concordant (ordered the same way by the two variables) minus the
probability that they are discordant, and tau-b divides this difference
by a normalizing factor (Appendix A). Therefore, with the margins fixed,
tau is quadratic in the joint distribution, whereas the measures above
are linear. The measure is created by
[`bvd_tau()`](https://zwulab.github.io/BVDdep/reference/bvd_tau.md), or
named by `"tau_a"` and `"tau_b"` for short, and
[`bvd_value()`](https://zwulab.github.io/BVDdep/reference/bvd_value.md)
and
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
accept it. For a contingency table, tau-b equals the sample value that
`stats::cor(method = "kendall")` gives. Tau-a, however, is defined with
the two subjects drawn with replacement, so a subject can be paired with
itself. Therefore, the usual sample tau-a, over the pairs of distinct
subjects, is $`n/(n - 1)`$ times the value that
[`bvd_value()`](https://zwulab.github.io/BVDdep/reference/bvd_value.md)
returns.

``` r

bvd_value(tab, "tau_b")
#> [1] 0.5246192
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
b_tau <- bvd_bounds(tab, "tau_b", given = "rho", at = bvd_printed("0.59"))
b_tau
#> Bounds of Kendall's tau-b
#> Held fixed: the row and column totals (a table of counts, 149 subjects)
#>             Pearson correlation of the scores, rho between 0.585 and
#>               0.595, printed as "0.59"; scores 1, 2, 3, 4
#> In the table given: 0.5246
#> Probability distributions:      0.2953 to 0.6643 (outer bounds, branch and bound)
#>     lower end: outer bound 0.2953, inner bound 0.2953 (at the table returned), gap 4.6e-09, gap_met, 31 nodes
#>     upper end: outer bound 0.6643, inner bound 0.6643 (at the table returned), gap 5.0e-09, gap_met, 31 nodes
#>     These are computed bounds, not a proof: each end lies between its
#>     two bounds only up to the tolerances of the solver, which works in
#>     floating point.
#> The two Frechet tables (the most discordant and the most concordant
#>     with these totals) give -0.7455 and 0.8334.
#> Note: Tables of counts: the range of Kendall's tau with a side
#>   condition is not computed when neither variable has two occupied
#>   categories. The range for probability distributions holds every table
#>   of counts that meets the condition, divided by n.
```

How the range of tau is computed depends on the case.

- **Nothing else is held.** The two Frechet tables attain the ends of
  the range, here -0.75 and 0.83, for probability distributions and for
  contingency tables alike.
- **One variable has only two categories with a positive total.** Then
  tau is linear in the joint distribution at fixed margins. Its ends are
  exact, for probability distributions and for contingency tables.
- **A measure is held, and both variables have three or more categories
  with a positive total.** This case needs a different algorithm.

The third case is that of the last call above, with the correlation held
at its printed value. Here the range is computed for probability
distributions by a branch-and-bound algorithm, which does not find each
end exactly. Instead, it returns two numbers that enclose the end. The
inner bound is the value of tau at a table that the algorithm returns,
so the end is at least as extreme as the inner bound. The outer bound is
a value that the end cannot pass, and no table comes with it. Rounded
outward, tau-b lies between 0.295 and 0.665. The observed tau-b, 0.52,
lies inside this range. For both ends, the inner and the outer bound
differ by at most $`5.0 \times 10^{-9}`$, which is within the tolerance
set by the argument `tol`. Because the solver works in floating-point
arithmetic, the two bounds come from a computation, not from a proof, as
the output says. In this case, the range for contingency tables is not
computed, and a note says so.

Finally, tau cannot be held fixed, and
[`bvd_region()`](https://zwulab.github.io/BVDdep/reference/bvd_region.md),
[`bvd_table()`](https://zwulab.github.io/BVDdep/reference/bvd_table.md)
and
[`bvd_attainable()`](https://zwulab.github.io/BVDdep/reference/bvd_attainable.md)
do not accept it.

## Where to look in a result

The table below lists, for each function, the fields of its result that
a user reads first.

| Function | What to read first |
|----|----|
| [`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md) | `$count` and `$probability`, each with `status`, `lower`, `upper`, `table_lower`, `table_upper`. `$count` also has `stat_lower` and `stat_upper`, the smallest and the largest value of the integer statistic of the measure (for example, the number of agreeing subjects). `$observed` is the value in the table given. `$conditions` records what was held fixed |
| [`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md) for Kendall’s tau | `$method`. Each part has `outer_lower` and `outer_upper`. With the branch-and-bound algorithm, `$probability$search` gives for each end its `status`, the `inner` and the `outer` bound, and the `gap` |
| [`bvd_attainable()`](https://zwulab.github.io/BVDdep/reference/bvd_attainable.md) | `$values`, a data frame with the candidate values and their status. `$tables`, a table for each attained value |
| [`bvd_region()`](https://zwulab.github.io/BVDdep/reference/bvd_region.md) | `$status`, then `$shape`, `$vertices` (the corners, counterclockwise), `$tables` (a distribution for each corner), `$reference` (the observed table and independence as points) |
| [`bvd_table()`](https://zwulab.github.io/BVDdep/reference/bvd_table.md) | `$status`, `$table`, `$values` (the values attained), `$independence_weight` |

## What the package does not do

- It treats two variables. Agreement among several raters at once is
  outside its scope.
- It covers the measures that are linear in the joint distribution once
  the margins are fixed, and Kendall’s tau (Section 7). Other measures
  that compare pairs of subjects are not covered.
- It reports which tables are possible, not which are likely. It gives
  no standard errors and no confidence intervals. If the margins are
  themselves estimates, the bounds are estimates too, and the package
  does not quantify their uncertainty.
- [`bvd_region()`](https://zwulab.github.io/BVDdep/reference/bvd_region.md)
  is for probability distributions. For contingency tables,
  [`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
  and
  [`bvd_attainable()`](https://zwulab.github.io/BVDdep/reference/bvd_attainable.md)
  give the range and the attainable values of one measure at a time.

## Cost

The package is designed for tables of the sizes that arise in studies of
agreement and in surveys. To give an idea of the computing time, we ran
it on a 10 by 10 table of about 3,000 subjects on a laptop (an arm64
Mac, R 4.6.2). Each call of
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md),
with one to three measures held at their observed values, took between
0.03 and 0.14 seconds, and the region of two measures took 0.15 seconds.
One slow operation is a complete run of
[`bvd_attainable()`](https://zwulab.github.io/BVDdep/reference/bvd_attainable.md)
over a long range, because it solves one optimization problem for each
candidate value. On that table, each problem took about 18 milliseconds,
so 2,346 candidate values took 43 seconds.

However, nothing guarantees how long an integer program will take, and a
small table can be slow too. For example, when the scores are not
integers, a held correlation has no integer statistic, and on
contingency tables it is held within a narrow band. For a 4 by 4 table
of 52 subjects with such scores, one call of
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
took 7 seconds. The argument `timeout` limits each program, and a search
that runs out of time is reported as unresolved. The same holds for the
branch-and-bound algorithm for Kendall’s tau. The arguments `timeout`
and `node_limit` limit its search for each end, and an end that reaches
a limit reports the two bounds found so far.

## Appendix A. The measures

Let $`P_{ij}`$ denote the proportion of subjects that the first variable
puts in category $`i`$ and the second variable puts in category $`j`$,
and let $`p_i`$ and $`q_j`$ denote the two margins.

| Name | Measure |
|----|----|
| `"agreement"` | $`\sum_i P_{ii}`$ |
| `"kappa"` | $`(p_o - p_e)/(1 - p_e)`$ with $`p_o = \sum_i P_{ii}`$ and $`p_e = \sum_i p_i q_i`$ |
| `"kappa_linear"` | the same with weighted agreement: $`p_o = \sum_{ij} w_{ij} P_{ij}`$, $`p_e = \sum_{ij} w_{ij} p_i q_j`$, $`w_{ij} = 1 - \lvert i - j\rvert/(k - 1)`$ for $`k`$ categories |
| `"kappa_quadratic"` | the same with $`w_{ij} = 1 - (i - j)^2/(k - 1)^2`$ |
| `"rho"` | the Pearson correlation of the scores $`x_i`$ and $`y_j`$ |
| `"spearman"` | the Pearson correlation of the midranks, $`\sum_{a < i} r_a + (r_i + 1)/2`$ for category $`i`$ of a margin of counts $`r`$ |
| `"tau_a"` | Kendall’s tau-a, $`T(P) = \sum_{ij} P_{ij} \sum_{kl} \mathrm{sgn}(i - k)\,\mathrm{sgn}(j - l)\, P_{kl}`$ |
| `"tau_b"` | Kendall’s tau-b, $`T(P)/\sqrt{d_X d_Y}`$ with $`d_X = 2 \sum_{i < k} p_i p_k`$ and $`d_Y = 2 \sum_{j < l} q_j q_l`$ |

[`bvd_kappa()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md)
creates a weighted kappa from a matrix of weights.
[`bvd_custom()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md)
defines a measure of the form
$`\alpha + \beta \sum_{ij} g(x_i, y_j) P_{ij}`$ from a function $`g`$ of
the two scores. For example, the following measure is the proportion of
subjects whose two ratings differ by at most one category:

``` r

near <- bvd_custom(function(x, y) abs(x - y) <= 1, label = "within one category")
bvd_value(tab, near)
#> [1] 0.8590604
bvd_bounds(tab, near, given = "kappa")
#> Bounds of within one category
#> Held fixed: the row and column totals (a table of counts, 149 subjects)
#>             Cohen's kappa = 0.207942, its value in the table given
#>               (number of agreeing subjects: 64)
#> In the table given: 0.8591 (number of subjects counted by g: 128)
#> Tables of counts (149 subjects): 0.4362 to 0.9933
#>     number of subjects counted by g: 65 to 148
#>     both ends are attained by a table; bvd_attainable() lists the values in between
#> Probability distributions:      0.4295 to 1
#>     average number of subjects counted by g in samples of 149: 64 to 149
#> The two Frechet tables (the most discordant and the most concordant
#>     with these totals) give 0.4228 and 1; neither has what is held
#>     fixed.
```

## Appendix B. How the bounds are computed

This appendix sketches the methods. Zhang and Wu (2026) give them in
full, with their proofs.

With the margins fixed, each measure of Appendix A except Kendall’s tau
is linear in the cells of the table. The tables with given margins are
described by linear equations, together with the condition that no cell
is negative. Therefore, the smallest and the largest value of a measure
are the optimal values of two linear programs. Holding a second measure
at a value or in an interval adds one or two linear conditions. For
contingency tables, the cells must also be integers, so the programs
become integer programs. The package solves both kinds of programs with
the HiGHS solver (through the R package `highs`). It then checks every
table that it returns: the margins, the conditions, and the value of the
measure.

For contingency tables, a condition on a measure is imposed on an
integer statistic that determines the measure. This statistic is the
number of agreeing subjects for agreement and kappa, the sum of the
distances $`\lvert i - j\rvert`$ or of their squares for the two
weighted kappas, and the sum of the products of the scores for the
correlation, when the scores are integers. This is why a stated value
such as 0.59 can turn out to be impossible. It is also why these
conditions need no tolerance, apart from an allowance for the roundoff
of converting a limit given as a number to the statistic. An observed
value or a printed value needs no allowance either. A measure without
such a statistic, for example a correlation whose scores do not differ
by integers, is instead held within a small tolerance (the argument
`tol`), and the result records the band that was used.

The region of two measures is found by maximizing linear combinations of
the two measures in a sequence of directions. Each maximization is a
linear program, and the sequence stops when the corners found describe
the whole polygon.

Kendall’s tau is quadratic in the table, so it needs its own methods.
When nothing else is held, the ends of its range are attained at the two
Frechet tables (Tchen, 1980). When one variable has only two categories
with a positive total, the quadratic part of tau vanishes at fixed
margins, and the linear and integer programs above apply. In the
remaining case, where a measure is held and both variables have three or
more such categories, the package uses a branch-and-bound algorithm,
which is a method of deterministic global optimization (Horst and Tuy,
1996). The idea is as follows. The package writes the changes of a table
that keep its margins in coordinates in which tau is a linear part plus
a weighted sum of squares of the coordinates, and the weights have both
signs. The algorithm splits the intervals of the coordinates whose
squares make the problem nonconvex. Each piece of this splitting is
called a node. At each node, it solves a linear program in which each
square is replaced by its secant over the interval or by tangents
(McCormick, 1976). The optimal value of this program bounds tau over the
node, and its table, once checked, gives a value of tau that is
attained. The search stops when the gap between the best attained value
and the largest bound is at most `tol`, in the units of the measure
asked for.

## References

Cambanis, S., Simons, G. and Stout, W. (1976). Inequalities for
$`E\,k(X, Y)`$ when the marginals are fixed. *Zeitschrift fuer
Wahrscheinlichkeitstheorie und verwandte Gebiete*, 36(4), 285-294.

Cohen, J. (1960). A coefficient of agreement for nominal scales.
*Educational and Psychological Measurement*, 20(1), 37-46.

Cohen, J. (1968). Weighted kappa: Nominal scale agreement with provision
for scaled disagreement or partial credit. *Psychological Bulletin*,
70(4), 213-220.

Horst, R. and Tuy, H. (1996). *Global Optimization: Deterministic
Approaches*, 3rd edition. Springer.

Landis, J. R. and Koch, G. G. (1977). The measurement of observer
agreement for categorical data. *Biometrics*, 33(1), 159-174.

McCormick, G. P. (1976). Computability of global solutions to factorable
nonconvex programs: Part I. Convex underestimating problems.
*Mathematical Programming*, 10(1), 147-175.

Tchen, A. H. (1980). Inequalities for distributions with given
marginals. *The Annals of Probability*, 8(4), 814-827.

Zhang, H. and Wu, Z. (2026). Attainable values of dependence measures
for two discrete variables. Manuscript.
