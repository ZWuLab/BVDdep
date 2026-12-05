# Changelog

## BVDdep 0.3.1

The first public release. For two discrete variables with given margins,
the package computes the following.

- [`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md):
  the attainable range of a dependence measure, alone or with one or
  more other measures held at a value, in an interval, or at a value as
  printed in a report
  ([`bvd_printed()`](https://zwulab.github.io/BVDdep/reference/bvd_printed.md)).
  The range is given for probability distributions and, when the margins
  are counts, for contingency tables, with a table that attains each
  end.
- [`bvd_attainable()`](https://zwulab.github.io/BVDdep/reference/bvd_attainable.md):
  the values between the two ends that a contingency table attains.
- [`bvd_region()`](https://zwulab.github.io/BVDdep/reference/bvd_region.md):
  the region of two measures, that is, the polygon of all pairs of
  values that they can take together, with a
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method.
- [`bvd_table()`](https://zwulab.github.io/BVDdep/reference/bvd_table.md)
  and
  [`bvd_sample()`](https://zwulab.github.io/BVDdep/reference/bvd_sample.md):
  a joint distribution or a contingency table with specified values of
  one or more measures, and samples from it.
- [`bvd_margins()`](https://zwulab.github.io/BVDdep/reference/bvd_margins.md):
  the input, as a table or as two margins, with scores for the
  categories. With `free = "column"` or `free = "row"`, only one margin
  is known, and
  [`bvd_bounds()`](https://zwulab.github.io/BVDdep/reference/bvd_bounds.md)
  computes over all tables with that margin, for exact agreement,
  Cohen’s kappa, a weighted kappa, and a user-defined measure with fixed
  constants.
  [`bvd_attainable()`](https://zwulab.github.io/BVDdep/reference/bvd_attainable.md)
  does so for exact agreement and for such a user-defined measure with
  integer values.
- The measures: the proportion of exact agreement
  ([`bvd_agreement()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md)),
  Cohen’s kappa and weighted kappa
  ([`bvd_kappa()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md),
  with named weights, a matrix of weights, or weights stated as
  fractions through `denominator`), the Pearson correlation of scores
  ([`bvd_rho()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md)),
  Spearman’s correlation
  ([`bvd_spearman()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md)),
  Kendall’s tau-a and tau-b
  ([`bvd_tau()`](https://zwulab.github.io/BVDdep/reference/bvd_tau.md)),
  and a user-defined linear measure
  ([`bvd_custom()`](https://zwulab.github.io/BVDdep/reference/bvd_measures.md)).
  [`bvd_value()`](https://zwulab.github.io/BVDdep/reference/bvd_value.md)
  computes a measure on a table.
- Kendall’s tau is quadratic in the joint distribution. With nothing
  else held, the ends of its range are at the two Frechet tables. With a
  measure held and neither variable binary, a branch-and-bound algorithm
  gives two computed bounds, an inner and an outer one, for each end of
  the range over the probability distributions. The table returned
  attains the inner bound.
- [`bvd_frechet()`](https://zwulab.github.io/BVDdep/reference/bvd_frechet.md)
  and
  [`bvd_superadditive()`](https://zwulab.github.io/BVDdep/reference/bvd_superadditive.md):
  the two Frechet tables of a pair of margins, and a check of the
  condition under which they attain the bounds of a measure.
- `ms_diagnosis`: the diagnoses of multiple sclerosis by two
  neurologists (Landis and Koch, 1977), the data of the examples.
