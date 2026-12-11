# Grid-search weight optimisation for gene rankings

Evaluates weight combinations on a simplex grid (weights non-negative
and summing to 1, in steps of `step_size`) for any number of ranking
metrics. For two metrics the weights are `(w, 1 - w)`; for three metrics
all valid triplets `(w1, w2, w3)` are tested; and the same generalises
to any number of metrics.

## Usage

``` r
optimize_weights(rankings, step_size = 0.1, max_combos = 20000L)
```

## Arguments

- rankings:

  A list of two or more named numeric vectors.

- step_size:

  Numeric step between 0 and 1 for the weight grid (default 0.1).

- max_combos:

  Integer safety cap on the number of weight combinations (default
  20000). Exceeding it is an error asking for a larger `step_size`,
  since a fine grid over many metrics explodes combinatorially.

## Value

A data frame with one weight column per metric (`w1`, `w2`, ...) and a
`ranking` list-column of the combined named numeric vectors.

## Examples

``` r
r1 <- c(A = 0.5, B = 0.3, C = 0.2)
r2 <- c(B = 0.6, C = 0.3, D = 0.1)
grid <- optimize_weights(list(r1, r2), step_size = 0.5)
```
