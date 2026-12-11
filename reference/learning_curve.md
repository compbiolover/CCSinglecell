# Learning curve: is a null power-limited or signal-limited?

Traces out-of-fold C-index against training-set size for the
`signature`, `clinical`, and `combined` models. If the `combined` curve
is still climbing at the full sample size, the cohort is
**power-limited** — more data could yet reveal a genomic gain. If it has
plateaued at (or below) the clinical curve, the null is
**signal-limited** — more of the same data will not help. This is
usually the single most convincing figure that a `dC ~ 0` result is
real.

## Usage

``` r
learning_curve(
  data,
  predictors,
  clinical,
  time = "time",
  event = "event",
  fractions = c(0.4, 0.55, 0.7, 0.85, 1),
  n_subsample = 10L,
  n_folds = 5L,
  alpha = 0.5,
  seed = 1L
)
```

## Arguments

- data, predictors, clinical, time, event:

  As in
  [`assess_null()`](https://compbiolover.github.io/CCSinglecell/reference/assess_null.md).

- fractions:

  Numeric training-size fractions to evaluate (default
  `c(0.4, 0.55, 0.7, 0.85, 1.0)`).

- n_subsample:

  Subsamples per fraction (default 10).

- n_folds, alpha, seed:

  Passed to
  [`cv_validate_survival()`](https://compbiolover.github.io/CCSinglecell/reference/cv_validate_survival.md)
  (each pass uses `n_repeats = 1`).

## Value

An object of class `learning_curve`: a list with `curve` (mean C-index
per model per fraction), `raw` (per-subsample rows), `combined_slope`
(mean combined C-index per subject added), and `meta`. Has a `print`
method and
[`plot_learning_curve()`](https://compbiolover.github.io/CCSinglecell/reference/plot_learning_curve.md).

## Details

Each `fraction` is subsampled `n_subsample` times (event-stratified),
one single-pass
[`cv_validate_survival()`](https://compbiolover.github.io/CCSinglecell/reference/cv_validate_survival.md)
is run per subsample, and the per-model C-indices are averaged. A
least-squares slope of the mean `combined` C-index against training size
summarizes the trend.

## See also

[`assess_null()`](https://compbiolover.github.io/CCSinglecell/reference/assess_null.md),
[`power_curve()`](https://compbiolover.github.io/CCSinglecell/reference/power_curve.md)

## Examples

``` r
# \donttest{
set.seed(1)
n <- 300
age <- rnorm(n, 60, 10)
g <- matrix(rnorm(n * 15), n, dimnames = list(NULL, paste0("g", 1:15)))
d <- data.frame(time = rexp(n, exp(0.04 * (age - 60))),
  event = rbinom(n, 1, 0.7), age = age, g)
learning_curve(d, predictors = paste0("g", 1:15), clinical = "age",
  fractions = c(0.5, 0.75, 1.0), n_subsample = 3)
#> Learning curve | up to n=300 | 3 subsamples/point | 15 genomic vs 1 clinical
#> 
#> Mean out-of-fold C-index vs training size:
#>  fraction   n signature clinical combined
#>      0.50 150     0.465    0.574    0.563
#>      0.75 225     0.477    0.592    0.586
#>      1.00 300     0.506    0.596    0.593
#> 
#> Combined-C slope: +0.00021 per subject added
#> => combined discrimination is still rising with n: POWER-limited -
#>    a larger cohort could yet expose a genomic gain.
# }
```
