# Kendall's tau

Kendall's tau is a dependence measure that compares pairs of subjects.
Tau-a is the probability that two subjects drawn at random are
concordant, that is, ordered the same way by the two variables, minus
the probability that they are discordant. Tau-b divides this difference
by a normalizing factor that the margins fix. `bvd_tau()` creates tau-a
or tau-b as the measure to compute or to bound.
[`bvd_value()`](https://zwulab.github.io/BVDdep/reference/bvd_value.md)
computes its value on a table.
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
computes its range over the tables with given margins, either alone or
with other measures held fixed. Kendall's tau can also be named by the
short names `"tau_a"` and `"tau_b"`.

## Usage

``` r
bvd_tau(type = c("a", "b"))
```

## Arguments

- type:

  `"a"` (the default) for tau-a, `"b"` for tau-b.

## Value

An object of class `bvd_measure`.

## Details

Let \\P\_{ij}\\ denote the proportion of subjects that the first
variable puts in category \\i\\ and the second variable puts in category
\\j\\, and let \\p_i\\ and \\q_j\\ denote the two margins. The numerator
of Kendall's tau is \$\$T(P) = \sum\_{i,j} P\_{ij} \sum\_{k,l}
\mathrm{sgn}(i - k)\\ \mathrm{sgn}(j - l)\\ P\_{kl}.\$\$ This is the
probability that two subjects drawn independently from \\P\\ are
concordant minus the probability that they are discordant. Tau-a is
\\T(P)\\, and tau-b is \\T(P) / \sqrt{d_X d_Y}\\, with the tie factors
\\d_X = 2 \sum\_{i \< k} p_i p_k\\ and \\d_Y = 2 \sum\_{j \< l} q_j
q_l\\. Tau uses only the order of the categories, not their scores.

**A contingency table.** For a contingency table, that is, a table of
counts \\N\\ of \\n\\ subjects, the value of tau-a is \\T(N / n)\\, and
tau-b divides it by \\\sqrt{d_X d_Y}\\ of the table's margins. Here the
two subjects are drawn with replacement, so a subject can be paired with
itself, which counts as a tie. Let \\C\\ and \\D\\ be the numbers of
concordant and of discordant pairs of distinct subjects. Then \\T(N / n)
= 2 (C - D) / n^2\\. The sample tau-a over the \\n (n - 1) / 2\\ pairs
of distinct subjects, \\(C - D) / \\n (n - 1) / 2\\\\, is therefore \\n
/ (n - 1)\\ times the value returned. Tau-b is the same in both
conventions. It equals `stats::cor(x, y, method = "kendall")` on the
\\n\\ pairs of ratings.

**Where tau is offered.** Tau is quadratic in the joint distribution,
not linear. Therefore, the package offers it as the measure of
[`bvd_value()`](https://zwulab.github.io/BVDdep/reference/bvd_value.md)
and of
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
only. It cannot be held fixed (in `given`).
[`bvd_region()`](https://zwulab.github.io/BVDdep/reference/bvd_region.md),
[`bvd_table()`](https://zwulab.github.io/BVDdep/reference/bvd_table.md),
[`bvd_attainable()`](https://zwulab.github.io/BVDdep/reference/bvd_attainable.md),
and
[`bvd_superadditive()`](https://zwulab.github.io/BVDdep/reference/bvd_superadditive.md)
do not accept it, and
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
does not accept it when one margin is free. Each of these uses stops
with a message. Tau-b is not defined when all subjects of one variable
fall in one category.

The section "Kendall's tau" of the help of
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
describes how the range of tau is computed.

**The checks of a returned table.** When the range is computed by the
branch-and-bound algorithm, the field `search` of a result of
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
gives the `violation` of each end. This is the largest violation of a
row of the program as the package prepares it, computed at the solver's
table before its negative cells are set to zero. The rows are of three
kinds: the cells, which must be nonnegative; the margins, in
probabilities; and the held conditions. A held condition enters after
its row and column effects are removed, after it is divided by its
largest coefficient, and after it is divided by the total mass. A table
is offered to the search only when this violation is at most
\\10^{-9}\\.

The table is then checked against the conditions as given, with
allowances of their own. Each margin must be within `tol` of its value,
relative to that value. Each held condition, as written, must hold
within `tol` in the units of its measure plus \\10^{-12}\\ times the sum
of the absolute values of its terms. Each held measure must be within
\\4\\\mathrm{tol} \max(1, \|l\|)\\ of each limit \\l\\. Therefore,
`violation` describes the program that was solved, not how closely the
returned table meets the conditions as given. The fields `held_lower`
and `held_upper` give the held measures at the two tables.

**Tau-b with a variable constant up to the tolerance.** Tau-b divides by
\\\sqrt{d_X d_Y}\\. Suppose that \\\min(d_X, d_Y)\\ is at most \\100
\times 2 (4\\\mathrm{tol} + 10^{-9})\\. Then a mass of the size of these
allowances can change tau-b by much more than `tol`. In this case,
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
with a measure held fixed reports both ends of the range of tau-b for
probability distributions as `"unresolved"`, with a note. A smaller
`tol` may resolve them, unless \\\min(d_X, d_Y) \le 2 \times 10^{-7}\\.

## References

Tchen, A. H. (1980). Inequalities for distributions with given
marginals. *The Annals of Probability*, 8(4), 814-827.

## See also

[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md),
[bvd_measures](https://zwulab.github.io/BVDdep/reference/bvd_measures.md)

## Examples

``` r
tab <- ms_diagnosis$winnipeg
bvd_value(tab, bvd_tau())         # tau-a, two subjects drawn with replacement
#> [1] 0.3488131
bvd_value(tab, bvd_tau("b"))      # tau-b
#> [1] 0.5246192

# tau-b equals the sample coefficient of the 149 pairs of ratings
x <- rep(row(tab), tab); y <- rep(col(tab), tab)
stats::cor(x, y, method = "kendall")
#> [1] 0.5246192

# the range of tau-b that the two margins allow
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
```
