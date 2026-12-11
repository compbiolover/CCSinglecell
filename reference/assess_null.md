# Is a null genomic gain distinguishable from noise? (permutation test)

[`cv_validate_survival()`](https://compbiolover.github.io/CCSinglecell/reference/cv_validate_survival.md)
can report that adding a genomic signature to the clinical baseline
yields `dC ~ 0`. This function decides whether that gain is any larger
than what a *randomly aligned* genomic block of the same size and
correlation structure would produce — the difference between "no signal"
and "signal too small to matter here."

## Usage

``` r
assess_null(
  data,
  predictors,
  clinical,
  time = "time",
  event = "event",
  n_perm = 200L,
  n_folds = 5L,
  n_repeats = 10L,
  alpha = 0.5,
  seed = 1L
)
```

## Arguments

- data:

  Data frame: one row per subject with `time`, `event`, `predictors`,
  and `clinical` columns.

- predictors:

  Character vector of genomic feature columns (the block whose
  incremental value is being tested).

- clinical:

  Character vector of clinical covariate columns (the baseline held
  fixed under the null). Required.

- time, event:

  Column names of follow-up time and 0/1 event indicator.

- n_perm:

  Number of predictor-block permutations (default 200).

- n_folds, n_repeats, alpha, seed:

  Passed to
  [`cv_validate_survival()`](https://compbiolover.github.io/CCSinglecell/reference/cv_validate_survival.md).
  `n_repeats` is used only for the reported full-strength interval; each
  permutation uses a single fixed-fold pass for speed and comparability.

## Value

An object of class `null_assessment`: a list with `observed` (the
single-pass gain), `observed_ci` (the full `n_repeats` gain with
interval and win-rate, from
[`cv_validate_survival()`](https://compbiolover.github.io/CCSinglecell/reference/cv_validate_survival.md)),
`null` (the vector of permuted gains), `p_value`, and `meta`. Has a
`print` method and
[`plot_null_assessment()`](https://compbiolover.github.io/CCSinglecell/reference/plot_null_assessment.md).

## Details

The observed statistic is the out-of-fold `combined - clinical` C-index
gain from a single event-stratified penalized-CV pass (the same engine
as
[`cv_validate_survival()`](https://compbiolover.github.io/CCSinglecell/reference/cv_validate_survival.md)).
The null distribution is built by **permuting only the rows of the
genomic predictor block** `n_perm` times — this breaks the genomics ↔
outcome link while leaving the clinical ↔ outcome signal (and the fold
assignment) intact, so the test isolates the *increment* genomics claims
to add. The one-sided empirical p-value is
`(1 + #{null >= observed}) / (1 + n_perm)`.

## See also

[`power_curve()`](https://compbiolover.github.io/CCSinglecell/reference/power_curve.md),
[`learning_curve()`](https://compbiolover.github.io/CCSinglecell/reference/learning_curve.md),
[`cv_validate_survival()`](https://compbiolover.github.io/CCSinglecell/reference/cv_validate_survival.md)

## Examples

``` r
# \donttest{
set.seed(1)
n <- 200
g <- matrix(rnorm(n * 15), n, dimnames = list(NULL, paste0("g", 1:15)))
age <- rnorm(n, 60, 10)
# genes are pure noise; only age drives survival
d <- data.frame(time = rexp(n, exp(0.04 * (age - 60))),
  event = rbinom(n, 1, 0.7), age = age, g)
assess_null(d, predictors = paste0("g", 1:15), clinical = "age",
  n_perm = 50, n_repeats = 5)
#> Permutation null for genomic increment | n=200 | 15 genomic vs 1 clinical | 50 perms
#> 
#> Observed gain (combined - clinical): dC = -0.020  [full: -0.020, -0.006], wins 0%
#> Permuted-block gains:   mean -0.001, 95% <= +0.003
#> Permutation p-value: 0.980
#> => observed gain is within the permutation null: no evidence the genomic
#>    block adds more than a randomly aligned block of the same size.
# }
```
