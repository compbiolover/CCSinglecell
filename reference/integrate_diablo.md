# Learn per-gene attributions with DIABLO (supervised multi-block)

The heavyweight, supervised counterpart to
[`learn_weights()`](https://compbiolover.github.io/CCSinglecell/reference/learn_weights.md).
Where
[`learn_weights()`](https://compbiolover.github.io/CCSinglecell/reference/learn_weights.md)
blends already-computed per-metric rankings without an outcome,
`integrate_diablo()` learns directly from the raw omics blocks *against
a response*: it fits DIABLO (`mixOmics::block.splsda`), a sparse
multi-block PLS discriminant model, and turns the learned block loadings
into a single per-feature attribution ranking. Genes (and miRNAs) that
the model relies on to separate the response classes score highest.

## Usage

``` r
integrate_diablo(
  blocks,
  response,
  ncomp = 2,
  keepX = NULL,
  normalize = TRUE,
  ...
)
```

## Arguments

- blocks:

  A **named** list of numeric matrices, one per omics layer, with
  **samples as rows** and features (genes / miRNAs) as columns. Every
  block must have the same samples in the same order (matched by row
  name).

- response:

  A per-sample class label (factor or coercible vector), length equal to
  the number of rows in each block. For a survival use case, pass a
  binarised outcome (e.g. high- vs low-risk).

- ncomp:

  Number of DIABLO components to fit (default 2). Attributions aggregate
  the absolute loadings across all components.

- keepX:

  Optional per-block feature-selection budget passed to
  `mixOmics::block.splsda()` — a named list (matching `blocks`) of
  integer vectors of length `ncomp`. `NULL` (default) keeps all
  features.

- normalize:

  Logical; if `TRUE` (default) the returned attributions are divided by
  their sum so they sum to 1.

- ...:

  Further arguments forwarded to `mixOmics::block.splsda()` (e.g. a
  custom `design`).

## Value

A named numeric vector of per-feature attributions (mean absolute
loading across components, pooled across blocks), sorted decreasing and
summing to 1 when `normalize = TRUE`. The fitted model is attached as
attribute `"model"` and the raw per-block loadings as `"loadings"`. The
result is a ready-to-use ranking: feed it to
[`score_rankings()`](https://compbiolover.github.io/CCSinglecell/reference/score_rankings.md)
as one metric, or use it directly as a learned, outcome-aware
integration.

## Details

This is the DIABLO backend planned in `ROADMAP.md` (Phase 3b). It is
gated behind the optional `mixOmics` dependency. The unsupervised
latent-factor backend (MOFA2) is not included: its Python/reticulate
backend is not installable in a plain R environment, so it cannot be
exercised end-to-end; add it the same way once `MOFA2` is available.

## Examples

``` r
# \donttest{
if (requireNamespace("mixOmics", quietly = TRUE)) {
  set.seed(1)
  n <- 30
  rna <- matrix(rnorm(n * 8), n, dimnames = list(paste0("s", 1:n), paste0("g", 1:8)))
  mir <- matrix(rnorm(n * 5), n, dimnames = list(paste0("s", 1:n), paste0("mir", 1:5)))
  grp <- factor(rep(c("low", "high"), each = n / 2))
  # make g1 and mir1 discriminate the groups
  rna[, "g1"] <- rna[, "g1"] + as.integer(grp) * 2
  mir[, "mir1"] <- mir[, "mir1"] - as.integer(grp) * 2
  attr_scores <- integrate_diablo(list(rna = rna, mir = mir), grp)
  head(attr_scores)
}
# }
```
