# A value as printed in a report

A report gives a dependence measure to a few digits, such as a kappa of
0.315. The value behind it can be anything that rounds to 0.315.
`bvd_printed()` turns the printed value into the interval of these
values. Then the measure can be held in that interval in
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md),
[`bvd_attainable()`](https://zwulab.github.io/BVDdep/reference/bvd_attainable.md),
and
[`bvd_region()`](https://zwulab.github.io/BVDdep/reference/bvd_region.md).
The interval can also be a target of
[`bvd_table()`](https://zwulab.github.io/BVDdep/reference/bvd_table.md).

## Usage

``` r
bvd_printed(value, digits = NULL)

# S3 method for class 'bvd_printed'
print(x, ...)
```

## Arguments

- value:

  The value as printed. It is best given as text, such as `"0.315"`,
  `"-0.41"`, `".59"` or `"53%"`, so that its digits and its trailing
  zeros are known. A number is accepted together with `digits`.

- digits:

  The number of decimal places printed, when `value` is a number. With
  text, it can be left `NULL`. If it is given, it must equal the number
  of decimal places of the text.

- x:

  A `bvd_printed` object.

- ...:

  Not used.

## Value

An object of class `bvd_printed`, a list with the following elements:
the `text` as read; the number of decimal places `digits`; `percent`,
which is `TRUE` for a value given in percent; the two limits `lower` and
`upper` as numbers; and the same two limits as integer numerators
`num_lower` and `num_upper` over the power of ten `den`.

## Details

A value printed with \\d\\ decimal places stands for the closed interval
from the value minus \\0.5 \times 10^{-d}\\ to the value plus \\0.5
\times 10^{-d}\\. For example, `"0.315"` stands for \\\[0.3145,
0.3155\]\\, and `"0.30"` stands for \\\[0.295, 0.305\]\\. A percentage
is read in its own units, so `"53%"` stands for \\\[0.525, 0.535\]\\,
and `"53.0%"` stands for \\\[0.5295, 0.5305\]\\.

Both limits are included. Therefore, the interval is the set of values
that some rounding rule prints as the given text. That is, a value
exactly half-way between two printed values belongs to both of their
intervals. For example, 0.125 lies between `"0.12"` and `"0.13"` and
belongs to both. A report seldom says how it rounded, and this
convention is the one that excludes no value that the report could have
meant.

The accepted text is an optional sign, digits with an optional decimal
point, and an optional percent sign, with at most 15 significant digits,
so that the two limits are held exactly. A number is never read as a
nearby shorter decimal. For example, `bvd_printed(0.3149, digits = 3)`
is an error, because 0.3149 is not a value printed with three decimal
places.

For contingency tables, that is, tables of counts, the package compares
a held agreement or kappa with the two limits in integer arithmetic,
when the weights of the kappa allow it and the numbers of the comparison
stay below \\2^{52}\\.
[`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
gives the details.

## Examples

``` r
bvd_printed("0.315")
#> Printed value "0.315": the interval from 0.3145 to 0.3155, both included
bvd_printed("53%")
#> Printed value "53%": the interval from 0.525 to 0.535, both included
bvd_printed(0.30, digits = 2)
#> Printed value "0.30": the interval from 0.295 to 0.305, both included

# The range of exact agreement when kappa is reported as 0.208
bvd_bounds(ms_diagnosis$winnipeg, "agreement", given = "kappa",
           at = bvd_printed("0.208"))
#> Bounds of exact agreement, P(X = Y)
#> Held fixed: the row and column totals (a table of counts, 149 subjects)
#>             Cohen's kappa between 0.2075 and 0.2085, printed as "0.208"
#>               (for tables of counts, number of agreeing subjects from
#>               64 to 64)
#> In the table given: 0.4295 (number of agreeing subjects: 64)
#> Tables of counts (149 subjects): 0.4295 to 0.4295
#>     number of agreeing subjects: 64 to 64
#>     both ends are attained by a table; bvd_attainable() lists the values in between
#> Probability distributions:      0.4292 to 0.4299
#>     average number of agreeing subjects in samples of 149: 63.95 to 64.06
#> The two Frechet tables (the most discordant and the most concordant
#>     with these totals) give 0.1409 and 0.4899; neither has what is held
#>     fixed.
```
