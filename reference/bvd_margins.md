# Margins of a two-way table

The margins of a two-way table are its row totals and its column totals.
For two raters, they say how often each rater used each category. This
function reads a two-way table, or the two margins alone, and records
how the other functions of the package should treat it. Most users never
call it, because every function that takes `x` accepts a table directly.
It is needed for three purposes: to give the two margins without a
table, to attach scores to the categories, and to say explicitly whether
the numbers are counts or probabilities.

## Usage

``` r
bvd_margins(
  x,
  y = NULL,
  scores_x = NULL,
  scores_y = NULL,
  type = c("auto", "probability", "count"),
  free = c("none", "column", "row")
)

# S3 method for class 'bvd_margins'
print(x, ...)
```

## Arguments

- x:

  A two-way table (a numeric matrix or a `table`), with the first
  variable in the rows and the second in the columns. Alternatively, a
  numeric vector that holds the margin of the first variable.

- y:

  The margin of the second variable, when `x` is a vector. Leave it
  `NULL` when `x` is a table.

- scores_x, scores_y:

  Numeric scores of the categories of the first and of the second
  variable, in strictly increasing order. They default to `1, 2, ...`.
  The scores are used by the Pearson correlation and by user-defined
  measures. The measures of agreement match the categories by their
  position and ignore the scores.

- type:

  How to read the numbers. With `"auto"` (the default), a table whose
  cells are all integers and whose total exceeds one is a table of
  counts, and a table that sums to one, to within \\10^{-8}\\, is a
  probability distribution. Anything else is an error. The values
  `"count"` and `"probability"` set the reading explicitly. With
  `"probability"`, the table is divided by its total.

- free:

  Which margin is not known. With `"none"` (the default), both margins
  are given. With `"column"`, only the margin of the first variable is
  known. It is given as the vector `x`, with `y = NULL`. With `"row"`,
  only the margin of the second variable is known. It is given as the
  vector `y`, with `x = NULL`. In both cases the table is square, with
  the categories of the known margin, and the other margin is whatever
  the table gives.
  [`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
  and
  [`bvd_attainable()`](https://zwulab.github.io/BVDdep/reference/bvd_attainable.md)
  accept such margins. The other functions stop with a message.

- ...:

  Not used.

## Value

An object of class `bvd_margins`, a list with the following elements:
the two margins as probabilities (`px`, `py`); the `type` (`"count"` or
`"probability"`); for a contingency table, the number of subjects `n`
and the margins as counts (`count_x`, `count_y`); the scores; the
category names; the `observed` table when `x` was a table; and `free`.
With a free margin, the elements of that margin (`py` and `count_y`, or
`px` and `count_x`) are `NULL`.

## Details

Counts and probabilities answer different questions. With counts, the
package also reports results for contingency tables, that is, tables of
counts of the same `n` subjects. These results say what a study of `n`
subjects could have produced. With probabilities, the package reports
results for probability distributions only.

A table of integer percentages that sum to 100 looks like a table of 100
subjects, and it is read as one. Give `type = "probability"` if that is
not what is meant. Similarly, a table of a single subject sums to one,
and it is read as a probability distribution unless `type = "count"` is
given.

A category with a zero total is allowed, and it stays in its place.

## Examples

``` r
# A table of two raters and four categories (counts of patients)
tab <- ms_diagnosis$winnipeg
bvd_margins(tab)
#> Margins (row and column totals) of a 4 by 4 table: a table of counts, 149 subjects
#>   first variable (rows):     44, 47, 35, 23
#>   second variable (columns): 84, 37, 11, 17
#>   scores: 1, 2, 3, 4 (rows); 1, 2, 3, 4 (columns)
#>   the observed table is kept

# The two margins alone, as probabilities
bvd_margins(c(0.2, 0.5, 0.3), c(0.3, 0.4, 0.3))
#> Margins (row and column totals) of a 3 by 3 table: a probability distribution
#>   first variable (rows):     0.2, 0.5, 0.3
#>   second variable (columns): 0.3, 0.4, 0.3
#>   scores: 1, 2, 3 (rows); 1, 2, 3 (columns)

# Scores other than 1, 2, 3
bvd_margins(c(0.2, 0.5, 0.3), c(0.3, 0.4, 0.3),
            scores_x = c(0, 1, 5), scores_y = c(0, 1, 5))
#> Margins (row and column totals) of a 3 by 3 table: a probability distribution
#>   first variable (rows):     0.2, 0.5, 0.3
#>   second variable (columns): 0.3, 0.4, 0.3
#>   scores: 0, 1, 5 (rows); 0, 1, 5 (columns)

# Only the first rater's counts are known
bvd_margins(c(44, 47, 35, 23), free = "column")
#> One margin of a 4 by 4 table: a table of counts, 149 subjects
#>   first variable (rows): 44, 47, 35, 23
#>   the margin of the second variable (columns) is free
```
