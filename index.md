# BVDdep

**The attainable range of a dependence measure between two discrete
variables with given margins, the attainable region of two measures, and
tables that attain them.**

Two raters classify the same subjects, and a report gives their margins
(the row totals and the column totals of their two-way table: how often
each rater used each category) and one dependence measure, say a Cohen’s
kappa of 0.21. How much does that number say? It is usually read against
a scale from $`-1`$ to 1. However, the margins rarely allow that whole
scale. When the two raters use the categories with different
frequencies, kappa cannot reach 1, and it may be confined to a much
shorter range. The same question arises for any two discrete variables,
for example, when a simulation needs a joint distribution with a chosen
kappa and a chosen correlation.

BVDdep computes what the margins leave open. With the margins held
fixed, it gives:

- the exact range of a measure;
- its range when one or more other measures are also held at reported
  values;
- the region of two measures, that is, the set of values that they can
  take together;
- a joint distribution with chosen values, from which data can be drawn.

Each bound of a range comes with a table that attains it. The measures
covered are Cohen’s kappa (Cohen, 1960), weighted kappa (Cohen, 1968),
the proportion of exact agreement, the Pearson correlation of scores,
Spearman’s correlation, Kendall’s tau, and any user-defined measure that
is the expected value of a function of the two categories. The margins
are taken as known exactly. Note that the results describe which tables
are possible. They are not confidence intervals and say nothing about
sampling variability. The methods are described by Zhang and Wu (2026).

As an example, two neurologists classified 149 patients into four
diagnostic classes (Landis and Koch, 1977). They agreed on 64 patients,
and kappa is 0.21. With their margins, kappa could not have been below
-0.39 or above 0.63 (first example of the next section). If the
correlation of their ratings is held fixed as well, at the value it has
in their table (about 0.59), they could still have agreed on as few as
32 or as many as 107 of the 149 patients, as the call below shows. For
this example, we checked the range, 32 to 107, against a complete
enumeration of all 1,951,811 contingency tables with these margins and
this correlation.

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
integers for the same 149 subjects. It is the part to quote about a
published table. The part “Probability distributions” is for joint
distributions, e.g., for a population or for the design of a simulation.
A joint distribution is not restricted to integers, so its range can be
slightly wider. A table that sums to one gives the second part only. The
correlation treats the four categories as the scores 1, 2, 3 and 4
unless other scores are given. Kappa and agreement need a square table
with the same categories in the rows and the columns.

## The computations

The examples below use the same table of 149 patients.

**The range of a measure.** When nothing is held fixed but the margins,
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
gives what the margins alone allow.

``` r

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
```

The last lines compare the bounds with the two Frechet tables, that is,
the most discordant and the most concordant tables with these margins.
For the correlation, these two tables always attain the bounds when
nothing else is held fixed. For kappa with more than two categories,
they generally do not, as here.

**The range when a second measure is held fixed.** The argument `given`
names the measure that is held, and `at` gives its value. Without `at`,
the measure is held at its value in the table, as in the first example.
A value that is known only after rounding is entered as an interval:

``` r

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
```

**The values in between.** For contingency tables, both ends are
attained, which means that a table with these margins reaches each of
them. However, not every value between them need be attained, and
[`bvd_attainable()`](https://zwulab.github.io/BVDdep/reference/bvd_attainable.md)
lists which are. For example, for the 69 New Orleans patients of the
same study, with the margins and the correlation held fixed, 5 numbers
of agreeing patients between the two ends are impossible:

``` r

bvd_attainable(ms_diagnosis$new_orleans, "agreement", given = "rho")
#> Attainable values of exact agreement, P(X = Y) on tables of counts (69 subjects)
#> Held fixed: the row and column totals
#>             Pearson correlation of the scores, rho = 0.651507, its
#>               value in the table given (sum of the products of the two
#>               scores: 536); scores 1, 2, 3, 4
#> number of agreeing subjects from 16 to 53: 33 of 38 whole numbers are attained
#> exact agreement, P(X = Y) from 0.2319 to 0.7681
#> not attained: 17, 18, 20, 23, 26
```

**The region of two measures.**
[`bvd_region()`](https://zwulab.github.io/BVDdep/reference/bvd_region.md)
returns the corners of the polygon of all pairs of values that two
measures can take together, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws it.

``` r

reg <- bvd_region(tab, c("rho", "agreement"))
plot(reg)
```

![A polygon in the plane of the correlation and exact agreement, with
the observed table marked inside
it.](reference/figures/README-region-1.png)

The filled point is the table given. The open point is the independence
table, that is, the table in which every cell is the product of its row
and column proportions.

**A joint distribution with chosen values.**
[`bvd_table()`](https://zwulab.github.io/BVDdep/reference/bvd_table.md)
constructs a joint distribution with chosen values of one or more
measures, and
[`bvd_sample()`](https://zwulab.github.io/BVDdep/reference/bvd_sample.md)
draws from it.

``` r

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
bvd_sample(200, tb, as = "table")
#>      [,1] [,2] [,3] [,4]
#> [1,]   56    5    0    1
#> [2,]   29   37    0    2
#> [3,]   31   11    3    1
#> [4,]    2    1    5   16
```

**One margin, and a value as printed.** When a report gives the margin
of one rater only, `bvd_margins(x, free = "column")` leaves the other
margin free, and
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
gives the range of agreement or of kappa over all tables with the known
margin. A value that is held as printed, such as a kappa of 0.208, is
entered as `bvd_printed("0.208")`. It stands for the interval that
extends half a unit of its last digit to each side.

**Kendall’s tau.**
[`bvd_tau()`](https://zwulab.github.io/BVDdep/reference/bvd_tau.md), or
`"tau_a"` and `"tau_b"` for short, gives Kendall’s tau as the measure to
bound. Kendall’s tau compares pairs of subjects, so it is quadratic in
the joint distribution, not linear like the other measures. When nothing
else is held, the ends of its range are attained at the two Frechet
tables. When a second measure is held and both variables have three or
more categories with a positive total, the range for probability
distributions is computed by a branch-and-bound algorithm. Each end is
then given as two computed bounds, an inner and an outer one, that
enclose it. They come from a computation in floating-point arithmetic,
not from a proof, as the output says:

``` r

bvd_bounds(tab, "tau_b", given = "rho", at = bvd_printed("0.59"))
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

## Installation

The package is installed from its GitHub repository. It needs the R
package `highs`, an interface to the HiGHS solver, which is on CRAN.

``` r

# install.packages("remotes")
remotes::install_github("ZWuLab/BVDdep", build_vignettes = TRUE)
```

## What the package does not do

- It treats two variables. Several raters or variables at once are
  outside its scope.
- It covers the measures that are linear in the joint distribution once
  the margins are fixed, and Kendall’s tau. Other measures that compare
  pairs of subjects are not covered, and tau cannot be held fixed.
- It reports which tables are possible, not which are likely. It gives
  no standard errors and no confidence intervals, and it takes the
  margins as known exactly.

The vignette,
[`vignette("BVDdep")`](https://zwulab.github.io/BVDdep/articles/BVDdep.md),
walks through the computations in more detail.

## Citation

The paper that describes the methods of the package is

Zhang, H. and Wu, Z. (2026). Attainable values of dependence measures
for two discrete variables. Manuscript.

`citation("BVDdep")` prints this reference.

## License

GPL (\>= 3).

> Developed with AI assistance; see
> [AI-USE.md](https://zwulab.github.io/BVDdep/AI-USE.md).

## References

Cohen, J. (1960). A coefficient of agreement for nominal scales.
*Educational and Psychological Measurement*, 20(1), 37-46.

Cohen, J. (1968). Weighted kappa: Nominal scale agreement with provision
for scaled disagreement or partial credit. *Psychological Bulletin*,
70(4), 213-220.

Landis, J. R. and Koch, G. G. (1977). The measurement of observer
agreement for categorical data. *Biometrics*, 33(1), 159-174.

Zhang, H. and Wu, Z. (2026). Attainable values of dependence measures
for two discrete variables. Manuscript.
