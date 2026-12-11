# Learn per-gene attributions with MOFA (unsupervised latent factors)

The unsupervised, latent-factor counterpart to
[`integrate_diablo()`](https://compbiolover.github.io/CCSinglecell/reference/integrate_diablo.md).
Where DIABLO learns against a response, `integrate_mofa()` needs no
outcome: it fits MOFA (`MOFA2::run_mofa`), an unsupervised multi-omics
factor model, and turns the learned per-view feature weights into a
single per-feature attribution ranking. Genes (and miRNAs) that load
strongly on the shared latent factors — the axes of coordinated
variation across omics layers — score highest.

## Usage

``` r
integrate_mofa(
  blocks,
  nfactors = 5,
  normalize = TRUE,
  use_basilisk = FALSE,
  ...
)
```

## Arguments

- blocks:

  A **named** list of numeric matrices, one per omics layer, with
  **samples as rows** and features (genes / miRNAs) as columns. Every
  block must have the same samples in the same order (matched by row
  name). (This is the same orientation
  [`integrate_diablo()`](https://compbiolover.github.io/CCSinglecell/reference/integrate_diablo.md)
  takes; MOFA's own features-by-samples layout is handled internally.)

- nfactors:

  Number of latent factors to fit (default 5). MOFA prunes factors that
  explain no variance, so the final attribution may pool over fewer.

- normalize:

  Logical; if `TRUE` (default) the returned attributions are divided by
  their sum so they sum to 1.

- use_basilisk:

  Passed to `MOFA2::run_mofa()`; if `TRUE`, MOFA2 manages its own Python
  environment via `basilisk` instead of the active `reticulate` binding.
  Default `FALSE`.

- ...:

  Further arguments merged into the MOFA **model** options (e.g.
  `likelihoods`, `spikeslab_weights`); see
  `MOFA2::get_default_model_options()`.

## Value

A named numeric vector of per-feature attributions (mean absolute factor
weight across factors, pooled across views), sorted decreasing and
summing to 1 when `normalize = TRUE`. The trained model is attached as
attribute `"model"` and the raw per-view weights as `"weights"`. The
result is a ready-to-use ranking: feed it to
[`score_rankings()`](https://compbiolover.github.io/CCSinglecell/reference/score_rankings.md)
as one metric, or use it directly as a learned, unsupervised
integration.

## Details

This is the MOFA backend from `ROADMAP.md` (Phase 3b). It is gated
behind the optional `MOFA2` package, which in turn drives a Python
`mofapy2` backend via `reticulate`. If no Python binding is configured,
the function looks for a virtualenv named `r-mofapy2` (created with
`mofapy2` installed); otherwise it respects `RETICULATE_PYTHON` / any
Python you have already initialised, or set `use_basilisk = TRUE` to let
MOFA2 manage its own environment.

## Examples

``` r
# \donttest{
if (requireNamespace("MOFA2", quietly = TRUE)) {
  set.seed(1)
  n <- 40
  rna <- matrix(rnorm(n * 8), n, dimnames = list(paste0("s", 1:n), paste0("g", 1:8)))
  mir <- matrix(rnorm(n * 5), n, dimnames = list(paste0("s", 1:n), paste0("mir", 1:5)))
  # a shared latent axis that couples g1 and mir1
  z <- rnorm(n)
  rna[, "g1"] <- 3 * z + rnorm(n, 0, 0.3)
  mir[, "mir1"] <- -3 * z + rnorm(n, 0, 0.3)
  attr_scores <- integrate_mofa(list(rna = rna, mir = mir))
  head(attr_scores)
}
# }
```
