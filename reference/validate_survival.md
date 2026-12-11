# Rigorously validate a survival signature

Evaluates a candidate gene / feature signature the way Phase 4 of the
roadmap asks for: a bootstrapped C-index, **always compared against a
clinical-only baseline** (and the two combined), with optional train →
external-cohort validation and a calibration table at a chosen time
horizon. Models are plain Cox proportional-hazards fits
([`survival::coxph`](https://rdrr.io/pkg/survival/man/coxph.html)); the
signature's linear predictor is the risk score.

## Usage

``` r
validate_survival(
  data,
  predictors,
  time = "time",
  event = "event",
  clinical = NULL,
  test = NULL,
  horizon = NULL,
  n_groups = 4L,
  n_boot = 1000L,
  seed = 1L
)
```

## Arguments

- data:

  Training data frame: one row per subject, with `time`, `event`, the
  `predictors`, and any `clinical` columns.

- predictors:

  Character vector of column names forming the signature to validate
  (e.g. genes surfaced by
  [`integrate_diablo()`](https://compbiolover.github.io/CCSinglecell/reference/integrate_diablo.md)
  /
  [`integrate_mofa()`](https://compbiolover.github.io/CCSinglecell/reference/integrate_mofa.md)).

- time, event:

  Column names of the follow-up time and 0/1 event indicator.

- clinical:

  Optional character vector of clinical covariate columns used for the
  baseline model (e.g. age, stage). Strongly recommended — a signature
  that cannot beat clinical variables alone has not earned its
  complexity.

- test:

  Optional external/held-out data frame with the same columns; when
  supplied, models are fit on `data` and evaluated on `test` (the honest
  setting). When `NULL`, evaluation is in-sample and optimistic.

- horizon:

  Optional time point for a calibration table (same units as `time`);
  `NULL` skips calibration.

- n_groups:

  Number of risk groups for calibration (default 4).

- n_boot, seed:

  Passed to
  [`cindex_ci()`](https://compbiolover.github.io/CCSinglecell/reference/cindex_ci.md).

## Value

An object of class `survival_validation`: a list with `cindex` (a data
frame, one row per model — `signature`, `clinical`, `combined` — with
`cindex`/`lower`/`upper`), `calibration` (a data frame or `NULL`), and
`meta`. Has `print` and
[`plot_calibration()`](https://compbiolover.github.io/CCSinglecell/reference/plot_calibration.md)
methods.

## Examples

``` r
# \donttest{
set.seed(1)
n <- 300
g1 <- rnorm(n); g2 <- rnorm(n); age <- rnorm(n, 60, 10)
lp <- 0.7 * g1 - 0.5 * g2 + 0.02 * age
d <- data.frame(
  time = rexp(n, rate = exp(lp - mean(lp))),
  event = rbinom(n, 1, 0.7), g1 = g1, g2 = g2, age = age
)
validate_survival(d, predictors = c("g1", "g2"), clinical = "age",
  horizon = 1, n_boot = 200)
#> Survival validation | in-sample (optimistic) evaluation | train n=300, eval n=300 | 2 predictors
#> 
#> C-index (bootstrap 95% CI):
#>      model cindex lower upper
#>  signature  0.700 0.652 0.742
#>   clinical  0.567 0.528 0.614
#>   combined  0.712 0.673 0.754
#> 
#> Calibration at t=1 (predicted vs observed survival):
#>  group  n predicted observed
#>      1 75     0.180    0.228
#>      2 75     0.440    0.367
#>      3 75     0.611    0.686
#>      4 75     0.777    0.763
# }
```
