# Plot a learning curve

Out-of-fold C-index against training-set size for the signature,
clinical, and combined models. A combined curve still rising at full n
signals a power-limited null; a plateau signals a signal-limited one.

## Usage

``` r
plot_learning_curve(lc)
```

## Arguments

- lc:

  A `learning_curve` from
  [`learning_curve()`](https://compbiolover.github.io/CCSinglecell/reference/learning_curve.md).

## Value

A ggplot2 object.
