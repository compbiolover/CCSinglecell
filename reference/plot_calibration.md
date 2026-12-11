# Plot a survival-validation calibration curve

Predicted vs observed survival at the horizon, one point per risk group,
with the observed Kaplan–Meier confidence interval and the `y = x` line
of perfect calibration.

## Usage

``` r
plot_calibration(validation)
```

## Arguments

- validation:

  A `survival_validation` object from
  [`validate_survival()`](https://compbiolover.github.io/CCSinglecell/reference/validate_survival.md)
  built with a `horizon`.

## Value

A ggplot object.
