# Bootstrap confidence interval for Harrell's C-index

The concordance (C) index with a non-parametric percentile bootstrap
interval. `risk` is a per-subject risk score where **higher = worse
survival** (e.g. a Cox linear predictor); the interval is obtained by
resampling subjects with replacement and recomputing C.

## Usage

``` r
cindex_ci(time, event, risk, n_boot = 1000L, conf = 0.95, seed = 1L)
```

## Arguments

- time:

  Numeric follow-up time per subject.

- event:

  Event indicator (1/`TRUE` = event, 0/`FALSE` = censored).

- risk:

  Numeric risk score, higher = higher hazard / shorter survival.

- n_boot:

  Number of bootstrap resamples (default 1000).

- conf:

  Confidence level (default 0.95).

- seed:

  Random seed (default 1).

## Value

A named numeric vector `c(cindex, lower, upper)`.

## Examples

``` r
set.seed(1)
risk <- rnorm(200)
time <- rexp(200, rate = exp(0.8 * risk))
event <- rbinom(200, 1, 0.7)
cindex_ci(time, event, risk, n_boot = 200)
#>    cindex     lower     upper 
#> 0.6516761 0.5949618 0.7048567 
```
