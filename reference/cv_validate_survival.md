# Repeated cross-validated survival validation (penalized)

The heavier-duty sibling of
[`validate_survival()`](https://compbiolover.github.io/CCSinglecell/reference/validate_survival.md).
A single train/test split has high variance and unpenalized Cox overfits
a wide signature; this runs **repeated k-fold cross-validation** with
**penalized (elastic-net) Cox** so the signature is selected-and-shrunk
honestly inside each training fold, and answers the question that
matters: *does adding the genomic signature to the clinical variables
improve out-of-fold discrimination, and how often?*

## Usage

``` r
cv_validate_survival(
  data,
  predictors,
  clinical,
  time = "time",
  event = "event",
  n_folds = 5L,
  n_repeats = 10L,
  alpha = 0.5,
  seed = 1L,
  group = NULL
)
```

## Arguments

- data:

  Data frame: one row per subject with `time`, `event`, `predictors`,
  and `clinical` columns.

- predictors:

  Character vector of candidate genomic feature columns (genes and/or
  miRNAs). Elastic-net selects among them within each fold.

- clinical:

  Character vector of clinical covariate columns (the baseline to beat).
  Required — the whole point is the comparison.

- time, event:

  Column names of follow-up time and 0/1 event indicator.

- n_folds, n_repeats:

  Cross-validation folds (default 5) and repeats (default 10).

- alpha:

  Elastic-net mixing parameter for the penalized fits (default 0.5; 1 =
  lasso, 0 = ridge).

- seed:

  Random seed (default 1).

- group:

  Optional column name holding a grouping such as cohort. When given,
  `n_folds` and `n_repeats` are ignored and each group is held out once
  (leave-one-group-out); `per_repeat` then has one row per held-out
  group, and intervals and win-rate are taken across groups.

## Value

An object of class `cv_survival_validation`: a list with `cindex` (a
data frame — `signature`, `clinical`, `combined` — each with the mean C
and a percentile interval across repeats), `delta` (the paired
`combined - clinical` C-index difference: mean, interval, and the
fraction of repeats where combined wins), `per_repeat` (the raw C
matrix), and `meta`. Has a `print` method.

## Details

Each repeat assigns event-stratified folds; every subject gets an
out-of-fold linear predictor from three models — the genomic `signature`
(elastic-net Cox over `predictors`), the `clinical` baseline
(unpenalized Cox), and `combined` (elastic-net Cox with the clinical
terms forced in via a zero penalty factor). One C-index per model per
repeat gives a distribution, not a single fragile number.

With `group` (for example a cohort or site column), folds are no longer
random: each group is held out once, the models are trained on all other
groups, and the C-index is computed within the held-out group. This is
internal-external validation, which tests whether the signature
transports across cohorts rather than across random splits of one pooled
sample.

## Examples

``` r
# \donttest{
set.seed(1)
n <- 250
g <- matrix(rnorm(n * 20), n, dimnames = list(NULL, paste0("g", 1:20)))
age <- rnorm(n, 60, 10)
lp <- 0.8 * g[, 1] - 0.6 * g[, 2] + 0.03 * age
d <- data.frame(time = rexp(n, exp(lp - mean(lp))), event = rbinom(n, 1, 0.7),
  age = age, g)
cv_validate_survival(d, predictors = paste0("g", 1:20), clinical = "age",
  n_repeats = 5)
#> Repeated CV survival validation | 5 x 5-fold | n=250 | 20 genomic vs 1 clinical | alpha=0.5
#> 
#> Out-of-fold C-index (mean [2.5%, 97.5%] across repeats):
#>      model cindex lower upper
#>  signature  0.687 0.673 0.697
#>   clinical  0.535 0.516 0.559
#>   combined  0.678 0.661 0.695
#> 
#> Adding genomics to clinical: dC = +0.143 [+0.136, +0.151], wins 100% of repeats
#> => interval above 0: genomics adds prognostic value beyond clinical.
# }
```
