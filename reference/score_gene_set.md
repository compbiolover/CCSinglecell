# Score an arbitrary set of genes

High-level wrapper that scores a user-supplied set of genes using one or
more of the package's ranking metrics and combines them into a single
score. This is the main entry point for the command-line tool and for
interactive "score my genes" workflows.

## Usage

``` r
score_gene_set(
  genes,
  expression_matrix,
  pseudotime = NULL,
  mirna_matrix = NULL,
  weights = NULL,
  renormalize = TRUE
)
```

## Arguments

- genes:

  A character vector of gene symbols, or a path to a gene file (see
  [`read_gene_list()`](https://compbiolover.github.io/CCSinglecell/reference/read_gene_list.md)).

- expression_matrix:

  Numeric matrix with genes as rows and cells as columns, or a
  `SummarizedExperiment` / `SingleCellExperiment` (see
  [`as_expression_matrix()`](https://compbiolover.github.io/CCSinglecell/reference/as_expression_matrix.md)).
  Must have row names (gene identifiers).

- pseudotime:

  Optional numeric vector of pseudotime values, one per cell (length
  `ncol(expression_matrix)`). Enables the `switchde` metric.

- mirna_matrix:

  Optional numeric matrix/data frame (genes x miRNAs) of interaction
  counts. Enables the `mirna` metric.

- weights:

  Optional metric weights: a numeric vector (one per available metric,
  in the order (mad, switchde, mirna) for the metrics present), the
  string `"learn"` for data-driven weights (see
  [`learn_weights()`](https://compbiolover.github.io/CCSinglecell/reference/learn_weights.md)),
  or `NULL` (default) for equal weights.

- renormalize:

  Logical; if `TRUE` (default) each metric's scores are renormalised to
  sum to 1 *across the requested gene set* before combining, so the
  combined score is a proportion within the set.

## Value

A data frame with one row per requested gene, sorted by `combined` score
(decreasing), containing:

- gene:

  Gene symbol.

- one column per available metric:

  `mad`, and optionally `switchde` / `mirna` — the (renormalised)
  per-metric score.

- combined:

  Weighted combination of the available metrics.

- rank:

  Integer rank (1 = highest combined score).

The `weights` used and the metric names are attached as attributes
`"weights"` and `"metrics"`.

## Details

Each metric is computed across the full `expression_matrix` (so scores
reflect a genome-wide ranking), then restricted to the requested
`genes`. The available metrics are:

- `mad`:

  Expression variability via
  [`calculate_mad()`](https://compbiolover.github.io/CCSinglecell/reference/calculate_mad.md).
  Always computed.

- `switchde`:

  Switch-like dynamics along a trajectory via
  [`calculate_switchde()`](https://compbiolover.github.io/CCSinglecell/reference/calculate_switchde.md).
  Computed only when `pseudotime` is supplied and the switchde package
  is available.

- `mirna`:

  Cancer-miRNA targeting via
  [`calculate_mirna()`](https://compbiolover.github.io/CCSinglecell/reference/calculate_mirna.md).
  Computed only when `mirna_matrix` is supplied.

Present metrics are blended with
[`combine_rankings()`](https://compbiolover.github.io/CCSinglecell/reference/combine_rankings.md)
using `weights` (equal weights by default). When only one metric is
available the combined score equals that metric.

## Examples

``` r
set.seed(1)
mat <- matrix(rnorm(200), nrow = 20,
  dimnames = list(paste0("g", 1:20), paste0("c", 1:10)))
score_gene_set(c("g1", "g5", "g10"), mat)
#>   gene       mad  combined rank
#> 1  g10 0.3603566 0.3603566    1
#> 2   g5 0.3207158 0.3207158    2
#> 3   g1 0.3189276 0.3189276    3
```
