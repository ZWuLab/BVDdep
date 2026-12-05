# Draw pairs from a joint distribution

Simulated data for two discrete variables are pairs of categories drawn
from a joint distribution, for example a distribution constructed by
[`bvd_table()`](https://zwulab.github.io/BVDdep/reference/bvd_table.md).
This function draws `n` independent pairs of categories from a joint
distribution given as a two-way table.

## Usage

``` r
bvd_sample(
  n,
  table,
  scores_x = NULL,
  scores_y = NULL,
  as = c("pairs", "table")
)
```

## Arguments

- n:

  The number of pairs to draw.

- table:

  A two-way table of probabilities or counts, or the result of
  [`bvd_table()`](https://zwulab.github.io/BVDdep/reference/bvd_table.md).
  The table is divided by its total.

- scores_x, scores_y:

  The values to report for the categories of the first and of the second
  variable. For a
  [`bvd_table()`](https://zwulab.github.io/BVDdep/reference/bvd_table.md)
  result, they default to the scores of its margins. Otherwise, they
  default to `1, 2, ...`.

- as:

  `"pairs"` (the default) returns a data frame with one row per pair and
  the columns `x` and `y`. `"table"` returns the contingency table of
  the sample, that is, its table of counts.

## Value

A data frame of `n` rows, or an integer matrix of counts.

## Details

A sample does not reproduce the distribution it comes from exactly. Its
margins and its dependence measures vary from sample to sample around
those of `table`. To get a contingency table of `n` subjects with
exactly the chosen margins, and with the chosen values of the measures
as closely as
[`bvd_table()`](https://zwulab.github.io/BVDdep/reference/bvd_table.md)
imposes them, use
[`bvd_table()`](https://zwulab.github.io/BVDdep/reference/bvd_table.md)
on margins of counts instead.

The draw uses the random number generator of R. Therefore, call
[`set.seed()`](https://rdrr.io/r/base/Random.html) first for a
reproducible sample.

## Examples

``` r
P <- matrix(c(0.30, 0.10,
              0.05, 0.55), 2, 2, byrow = TRUE)
set.seed(1)
bvd_sample(100, P, as = "table")
#>      [,1] [,2]
#> [1,]   32   14
#> [2,]    5   49
head(bvd_sample(100, P, scores_x = c(0, 1), scores_y = c(0, 1)))
#>   x y
#> 1 0 0
#> 2 1 1
#> 3 1 1
#> 4 1 1
#> 5 1 1
#> 6 0 0
```
