# Score a gene set from an arbitrary set of gene rankings

The generic engine behind
[`score_gene_set()`](https://compbiolover.github.io/CCSinglecell/reference/score_gene_set.md)
and
[`score_multiomics()`](https://compbiolover.github.io/CCSinglecell/reference/score_multiomics.md).
Given a named list of per-metric gene rankings (one per omics layer /
metric), it restricts each to the requested genes, optionally
renormalizes within the gene set, and blends them into a single combined
score with
[`combine_rankings()`](https://compbiolover.github.io/CCSinglecell/reference/combine_rankings.md).

## Usage

``` r
score_rankings(genes, rankings, weights = NULL, renormalize = TRUE)
```

## Arguments

- genes:

  A character vector of gene symbols, or a path to a gene file (see
  [`read_gene_list()`](https://compbiolover.github.io/CCSinglecell/reference/read_gene_list.md)).

- rankings:

  A **named** list of named numeric vectors. Each element is one
  metric's genome-wide ranking; the list name becomes the metric's
  column name in the output.

- weights:

  Optional metric weights. Either a numeric vector (one per element of
  `rankings`, in list order; rescaled to sum to 1), the string `"learn"`
  to learn data-driven weights with
  [`learn_weights()`](https://compbiolover.github.io/CCSinglecell/reference/learn_weights.md),
  or `NULL` (default) for equal weights.

- renormalize:

  Logical; if `TRUE` (default) each metric is renormalised to sum to 1
  across the requested gene set before combining.

## Value

A data frame with one row per gene, sorted by `combined` (decreasing):
`gene`, one column per metric, `combined`, and `rank`. The weights used
and metric names are attached as attributes `"weights"` and `"metrics"`.

## Examples

``` r
r1 <- c(g1 = 0.5, g2 = 0.3, g3 = 0.2)
r2 <- c(g2 = 0.6, g3 = 0.3, g4 = 0.1)
score_rankings(c("g1", "g2", "g3"), list(expression = r1, methylation = r2))
#>   gene expression methylation  combined rank
#> 1   g2        0.3   0.6666667 0.4833333    1
#> 2   g3        0.2   0.3333333 0.2666667    2
#> 3   g1        0.5   0.0000000 0.2500000    3
```
