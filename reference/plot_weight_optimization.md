# Plot metric-weight optimisation results

Visualises how model performance (e.g. concordance / C-index) varies
across the grid of metric weights explored during optimisation. For two
metrics a line chart of performance versus the first weight is drawn;
for three metrics a `w1` x `w2` heatmap is drawn (the third weight is
`1 - w1 - w2`).

## Usage

``` r
plot_weight_optimization(
  results,
  metric_col = "cindex",
  title = "Weight optimisation"
)
```

## Arguments

- results:

  A data frame with weight columns (`w1`, `w2`, and optionally `w3`) and
  a performance column (default name `cindex`). This can be built by
  evaluating each row of an
  [`optimize_weights()`](https://compbiolover.github.io/CCSinglecell/reference/optimize_weights.md)
  grid.

- metric_col:

  Name of the performance column (default `"cindex"`).

- title:

  Optional plot title.

## Value

A ggplot2 object.

## Examples

``` r
grid <- data.frame(w1 = seq(0, 1, 0.1), w2 = seq(1, 0, -0.1))
grid$cindex <- 0.5 + 0.2 * grid$w1 - 0.15 * grid$w1^2
plot_weight_optimization(grid)
```
