# Plot a permutation-null assessment

Histogram of the permuted-block `combined - clinical` gains with the
observed gain marked, so the reader can see at a glance whether the real
genomic block lands inside or beyond the noise band.

## Usage

``` r
plot_null_assessment(assessment)
```

## Arguments

- assessment:

  A `null_assessment` from
  [`assess_null()`](https://compbiolover.github.io/CCSinglecell/reference/assess_null.md).

## Value

A ggplot2 object.
