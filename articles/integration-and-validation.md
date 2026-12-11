# Multi-omics integration and survival validation

## Score across arbitrary omics layers

[`score_gene_set()`](https://compbiolover.github.io/CCSinglecell/reference/score_gene_set.md)
covers the built-in metrics. For **truly multi-omics** scoring — any
number of layers, any scoring function — use
[`score_multiomics()`](https://compbiolover.github.io/CCSinglecell/reference/score_multiomics.md)
with one
[`omics_block()`](https://compbiolover.github.io/CCSinglecell/reference/omics_block.md)
per layer. A block pairs an omics data object with a metric (a built-in
name or your own `data -> named gene ranking` function):

``` r

blocks <- list(
  omics_block("expression",  expr, "mad"),
  omics_block("mirna",        mir,  "mirna"),
  omics_block("methylation",  meth, function(m) sort(apply(m, 1, sd), decreasing = TRUE)),
  omics_block("cnv",          cnv,  function(m) sort(rowMeans(abs(m)), decreasing = TRUE))
)
scores <- score_multiomics(genes, blocks)      # weights default to equal
plot_score_contributions(scores)               # per-layer decomposition
```

[`combine_rankings()`](https://compbiolover.github.io/CCSinglecell/reference/combine_rankings.md)
and
[`optimize_weights()`](https://compbiolover.github.io/CCSinglecell/reference/optimize_weights.md)
are no longer capped at three metrics — they generalize to any number of
layers. See `ROADMAP.md` for where this is heading (heavyweight
MOFA/DIABLO backends, rigorous survival evaluation).

### Learn the weights instead of guessing them

Rather than equal weights or a grid search, let the data set the blend:

``` r

scores <- score_multiomics(genes, blocks, weights = "learn")
attr(scores, "weights")   # data-driven weights, one per layer
```

`weights = "learn"` (also accepted by
[`score_gene_set()`](https://compbiolover.github.io/CCSinglecell/reference/score_gene_set.md))
calls
[`learn_weights()`](https://compbiolover.github.io/CCSinglecell/reference/learn_weights.md),
which runs a PCA on the gene-by-metric score matrix and weights each
layer by its loading on the dominant shared axis of variation — so
co-varying, informative metrics count more and flat/idiosyncratic ones
count less. It’s dependency-free and unsupervised.

For a *supervised*, outcome-aware alternative,
[`integrate_diablo()`](https://compbiolover.github.io/CCSinglecell/reference/integrate_diablo.md)
fits DIABLO (`mixOmics::block.splsda`) on the raw omics blocks against a
response and returns the learned per-gene (and per-miRNA) loadings as a
ranking you can feed straight back into
[`score_rankings()`](https://compbiolover.github.io/CCSinglecell/reference/score_rankings.md):

``` r

# blocks: samples x features; grp: a per-sample class label (e.g. high/low risk)
attr_scores <- integrate_diablo(list(rna = rna, mir = mir), grp)
```

For an *unsupervised* alternative,
[`integrate_mofa()`](https://compbiolover.github.io/CCSinglecell/reference/integrate_mofa.md)
fits MOFA (`MOFA2::run_mofa`) — latent factors of coordinated variation
across the omics layers, no outcome needed — and returns the
per-gene/per-miRNA factor weights as a ranking:

``` r

attr_scores <- integrate_mofa(list(rna = rna, mir = mir))
```

[`integrate_diablo()`](https://compbiolover.github.io/CCSinglecell/reference/integrate_diablo.md)
is gated behind `mixOmics`;
[`integrate_mofa()`](https://compbiolover.github.io/CCSinglecell/reference/integrate_mofa.md)
behind `MOFA2` and a Python `mofapy2` backend (via `reticulate` — it
auto-discovers a `r-mofapy2` virtualenv, or set `use_basilisk = TRUE`).

### Validate a signature against a clinical baseline

Finding a signature is easy; earning it is not.
[`validate_survival()`](https://compbiolover.github.io/CCSinglecell/reference/validate_survival.md)
fits a Cox model on your candidate genes and reports a bootstrap C-index
**next to a clinical-only baseline** (and the two combined), with
held-out evaluation and a calibration table:

``` r

v <- validate_survival(
  train, predictors = signature_genes, clinical = c("age", "stage"),
  test = held_out, horizon = 365 * 3
)
v                    # C-index (bootstrap 95% CI) for signature / clinical / combined
plot_calibration(v)  # predicted vs observed survival at the horizon
```

If the signature can’t clear the clinical baseline out-of-sample, that’s
the harness doing its job — not a bug.

### Interrogate a null result

A `ΔC ≈ 0` is only the beginning of the story: it doesn’t say *why*. Is
there genuinely no signal, or was the cohort too small and censored to
detect the signal that exists? Three diagnostics turn a bare null into a
defensible, quantified claim — all driven by the same penalized-CV
engine as
[`cv_validate_survival()`](https://compbiolover.github.io/CCSinglecell/reference/cv_validate_survival.md):

``` r

# 1. Is the observed gain any bigger than a randomly aligned block? (p-value)
assess_null(d, predictors = signature, clinical = c("age", "stage"), n_perm = 200)

# 2. What ΔC could this cohort even have detected? (the detectable floor)
power_curve(d, predictors = signature, clinical = c("age", "stage"))

# 3. Is the null power-limited (curve still rising) or signal-limited (plateaued)?
plot_learning_curve(learning_curve(d, predictors = signature, clinical = c("age", "stage")))
```

- **[`assess_null()`](https://compbiolover.github.io/CCSinglecell/reference/assess_null.md)**
  permutes only the genomic block (keeping the clinical ↔︎ outcome signal
  intact) and returns a one-sided permutation p-value for the
  `combined − clinical` gain. A large p means the observed increment is
  indistinguishable from a random block of the same size.
- **[`power_curve()`](https://compbiolover.github.io/CCSinglecell/reference/power_curve.md)**
  injects a synthetic prognostic feature of known strength into the
  outcome and measures how often the harness recovers it, reporting the
  **minimum detectable effect** at a target power. It bounds the null:
  “a true gain below ΔC ≈ *x* would have been missed here.”
- **[`learning_curve()`](https://compbiolover.github.io/CCSinglecell/reference/learning_curve.md)**
  traces out-of-fold C-index against training-set size. A `combined`
  curve still climbing at full *n* is **power-limited** (more data could
  help); a plateau is **signal-limited** (it won’t).

Together these let you report a null the field can trust: *the increment
isn’t significant (p), the cohort could only have seen effects above a
floor (power), and discrimination has/​hasn’t plateaued (learning
curve).* A reproducible null is a result, not a dead end.
