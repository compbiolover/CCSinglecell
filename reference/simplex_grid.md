# Enumerate a simplex grid of weights

Returns all length-`n` weight vectors whose entries are non-negative
multiples of `step_size` and sum to 1. Used by
[`optimize_weights()`](https://compbiolover.github.io/CCSinglecell/reference/optimize_weights.md).

## Usage

``` r
simplex_grid(n, step_size)
```

## Arguments

- n:

  Number of metrics (\>= 1).

- step_size:

  Grid step in (0, 1\]; `1 / step_size` should be (close to) an integer.

## Value

A numeric matrix with `n` columns; each row sums to 1.
