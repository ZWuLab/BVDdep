# Do the two Frechet tables attain the bounds of a measure?

For some dependence measures, the two Frechet tables of
[`bvd_frechet()`](https://zwulab.github.io/BVDdep/reference/bvd_frechet.md)
attain the smallest and the largest value of the measure, whatever the
margins. This function checks the condition, called superadditivity,
under which this is guaranteed.

## Usage

``` r
bvd_superadditive(measure, x, tol = 1e-12)
```

## Arguments

- measure:

  The measure: a short name such as `"kappa_linear"`, or an object from
  [`bvd_kappa()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md),
  [`bvd_rho()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md),
  [`bvd_agreement()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md),
  or
  [`bvd_custom()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md).

- x:

  A two-way table, the result of
  [`bvd_margins()`](https://zwulab.github.io/BVDdep/reference/bvd_margins.md),
  or a single integer. The integer is the number of categories, for a
  measure whose kernel depends only on that number, such as weighted
  kappa.

- tol:

  The tolerance of the signs. A difference of at least `-tol` counts as
  nonnegative, and a difference of at most `tol` counts as nonpositive.
  Each difference of the entries as stored is compared with `-tol` and
  `tol` exactly. Therefore, with `tol = 0`, the answer is decided by the
  exact signs. With a positive `tol`, a kernel with slightly negative
  differences can be called superadditive, and the statement on the
  Frechet tables then holds only approximately.

## Value

A list with

- `superadditive`: `TRUE` when every adjacent mixed difference of the
  kernel is nonnegative (at least `-tol`). With `tol = 0`, the upper
  Frechet table then attains the largest value of the measure and the
  lower Frechet table attains the smallest, for every pair of margins.
  The condition is sufficient, not necessary: for particular margins,
  the Frechet tables can attain the bounds of a measure that is neither
  superadditive nor subadditive.

- `subadditive`: `TRUE` when every difference is nonpositive. Then the
  roles of the two Frechet tables are exchanged.

- `min_difference` and `max_difference`: the smallest and the largest of
  the differences defined under Details.

- `where_min` and `where_max`: the \\(i, j)\\ at which each of these two
  differences occurs.

## Details

Once the margins are given, the measure is linear in the joint
distribution. Write it as \\\alpha + \beta \sum\_{ij} g\_{ij} P\_{ij}\\.
The function looks at the kernel \\k\_{ij} = \beta g\_{ij}\\ and
computes its adjacent mixed differences \$\$k\_{i+1,j+1} - k\_{i+1,j} -
k\_{i,j+1} + k\_{ij}.\$\$ If all of them are nonnegative, the kernel is
superadditive. Then the Frechet tables attain the bounds for every pair
of margins, when no other measure is held fixed (Tchen 1980; Cambanis,
Simons and Stout 1976).

A `FALSE` answer says only that this guarantee is missing. For a
particular pair of margins, the Frechet tables may still attain the
bounds, and
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
reports whether they do.

A table with a single row or a single column has no mixed difference.
The function then returns `TRUE` for both properties.

Each mixed difference is the sum of four entries with signs. The
function holds it exactly, as an error-free sum of the four terms in
double precision. The two answers compare these exact sums with `-tol`
and `tol`. Therefore, entries of very different sizes do not hide a
nonzero difference. The reported differences are rounded to doubles only
for display. Each of them is within about one unit in the last place of
the exact difference and has its exact sign. If an entry, or the slope
\\\beta\\ of the measure times an entry, is too large for double
precision, the function warns and returns `NA`.

## References

Cambanis, S., Simons, G. and Stout, W. (1976). Inequalities for \\E k(X,
Y)\\ when the marginals are fixed. *Zeitschrift fuer
Wahrscheinlichkeitstheorie und verwandte Gebiete*, 36(4), 285-294.

Tchen, A. H. (1980). Inequalities for distributions with given
marginals. *The Annals of Probability*, 8(4), 814-827.

## Examples

``` r
bvd_superadditive("kappa", 4)            # not superadditive
#> $superadditive
#> [1] FALSE
#> 
#> $subadditive
#> [1] FALSE
#> 
#> $min_difference
#> [1] -1.333333
#> 
#> $max_difference
#> [1] 2.666667
#> 
#> $where_min
#> i j 
#> 2 1 
#> 
#> $where_max
#> i j 
#> 1 1 
#> 
bvd_superadditive("kappa_quadratic", 4)  # superadditive
#> $superadditive
#> [1] TRUE
#> 
#> $subadditive
#> [1] FALSE
#> 
#> $min_difference
#> [1] 0.8
#> 
#> $max_difference
#> [1] 0.8
#> 
#> $where_min
#> i j 
#> 1 1 
#> 
#> $where_max
#> i j 
#> 3 1 
#> 
bvd_superadditive("kappa", 2)            # superadditive on two categories
#> $superadditive
#> [1] TRUE
#> 
#> $subadditive
#> [1] FALSE
#> 
#> $min_difference
#> [1] 4
#> 
#> $max_difference
#> [1] 4
#> 
#> $where_min
#> i j 
#> 1 1 
#> 
#> $where_max
#> i j 
#> 1 1 
#> 
```
