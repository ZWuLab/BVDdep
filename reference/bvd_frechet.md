# The two Frechet tables of a pair of margins

Returns the two extreme tables with the given margins. In the upper
Frechet table, the two variables are as concordant as the margins allow.
That is, the lowest categories of one variable go with the lowest
categories of the other. In the lower Frechet table, the two variables
are as discordant as the margins allow.

## Usage

``` r
bvd_frechet(x)
```

## Arguments

- x:

  A two-way table (a numeric matrix or a `table`) or the result of
  [`bvd_margins()`](https://zwulab.github.io/BVDdep/reference/bvd_margins.md).

## Value

A list with the matrices `upper` and `lower`. They hold counts when the
margins are counts, and probabilities otherwise.

## Details

For many dependence measures, these two tables attain the largest and
the smallest value that the margins allow. For example, this holds for
the Pearson correlation. However, it does not hold for every measure.
For Cohen's kappa with three or more categories, the bounds are
generally attained by other tables.
[`bvd_superadditive()`](https://zwulab.github.io/BVDdep/reference/bvd_superadditive.md)
checks a condition on the kernel under which the first case holds for
every pair of margins, and
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
reports the values at the two Frechet tables next to the exact bounds.

## References

Tchen, A. H. (1980). Inequalities for distributions with given
marginals. *The Annals of Probability*, 8(4), 814-827.

## Examples

``` r
bvd_frechet(bvd_margins(c(10, 20, 30), c(25, 25, 10)))
#> $upper
#>      [,1] [,2] [,3]
#> [1,]   10    0    0
#> [2,]   15    5    0
#> [3,]    0   20   10
#> 
#> $lower
#>      [,1] [,2] [,3]
#> [1,]    0    0   10
#> [2,]    0   20    0
#> [3,]   25    5    0
#> 
```
