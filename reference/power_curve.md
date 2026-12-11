# Detectable-effect (power) curve for an incremental genomic signature

A `dC ~ 0` result is only interpretable once you know what `dC` the
cohort could have detected in the first place. This runs a
**semi-synthetic power analysis**: it preserves the real clinical linear
predictor, sample size and event rate, then injects a single synthetic
prognostic feature of known strength into the outcome *and* into the
predictor block, and measures how often the
[`cv_validate_survival()`](https://compbiolover.github.io/CCSinglecell/reference/cv_validate_survival.md)
harness recovers a positive gain. Sweeping the injected effect size
traces the harness's power curve and pins down the **minimum detectable
effect** at a target power.

## Usage

``` r
power_curve(
  data,
  predictors,
  clinical,
  time = "time",
  event = "event",
  effect_sizes = c(0, 0.1, 0.2, 0.35, 0.5),
  n_sim = 20L,
  power_target = 0.8,
  n_folds = 5L,
  n_repeats = 5L,
  alpha = 0.5,
  seed = 1L
)
```

## Arguments

- data, predictors, clinical, time, event:

  As in
  [`assess_null()`](https://compbiolover.github.io/CCSinglecell/reference/assess_null.md).
  `clinical` is required (its fitted linear predictor is the retained
  baseline).

- effect_sizes:

  Numeric vector of injected effect sizes on the hazard-log scale
  (default `c(0, 0.1, 0.2, 0.35, 0.5)`). `0` estimates the
  false-positive rate.

- n_sim:

  Simulations per effect size (default 20).

- power_target:

  Target detection rate for the minimum detectable effect (default 0.8).

- n_folds, n_repeats, alpha, seed:

  Passed to
  [`cv_validate_survival()`](https://compbiolover.github.io/CCSinglecell/reference/cv_validate_survival.md).

## Value

An object of class `power_curve`: a list with `curve` (a data frame:
`effect`, `mean_delta`, `detect_rate`), `mde`, `mde_delta`,
`power_target`, and `meta`. Has a `print` method and
[`plot_power_curve()`](https://compbiolover.github.io/CCSinglecell/reference/plot_power_curve.md).

## Details

For each `effect_size` and simulation, a standardized signal `s` is
drawn; survival times are regenerated from the hazard
`exp(clinical_lp + effect_size * s)` (so the clinical signal is retained
and `s` is the only genomic signal present), `s` is appended to
`predictors`, and the harness is run. Detection is `dC` lower bound
`> 0`. The reported `mde` is the smallest injected effect whose
detection rate reaches `power_target`, with `mde_delta` its mean
recovered `dC`.

## See also

[`assess_null()`](https://compbiolover.github.io/CCSinglecell/reference/assess_null.md),
[`learning_curve()`](https://compbiolover.github.io/CCSinglecell/reference/learning_curve.md)

## Examples

``` r
# \donttest{
set.seed(1)
n <- 200
age <- rnorm(n, 60, 10)
g <- matrix(rnorm(n * 15), n, dimnames = list(NULL, paste0("g", 1:15)))
d <- data.frame(time = rexp(n, exp(0.04 * (age - 60))),
  event = rbinom(n, 1, 0.7), age = age, g)
power_curve(d, predictors = paste0("g", 1:15), clinical = "age",
  effect_sizes = c(0, 0.3, 0.6), n_sim = 5, n_repeats = 5)
#> Detectable-effect analysis | n=200 | 5 sims/effect | 15 genomic + 1 planted vs 1 clinical
#> 
#> Injected effect -> recovered gain & detection rate:
#>  effect mean_delta detect_rate
#>     0.0     -0.003         0.0
#>     0.3      0.017         0.8
#>     0.6      0.045         0.8
#> 
#> Minimum detectable effect (80% power): effect >= 0.30  (mean recovered dC ~ +0.017)
#> => a true incremental gain below this floor would be missed here.
# }
```
