# Plot the top-scoring genes

Draws a horizontal lollipop chart of the highest combined-score genes
from a
[`score_gene_set()`](https://compbiolover.github.io/CCSinglecell/reference/score_gene_set.md)
result.

## Usage

``` r
plot_gene_scores(scores, top_n = 20, title = "Top scoring genes")
```

## Arguments

- scores:

  A data frame returned by
  [`score_gene_set()`](https://compbiolover.github.io/CCSinglecell/reference/score_gene_set.md)
  (must contain `gene` and `combined` columns).

- top_n:

  Integer; number of top genes to display (default 20).

- title:

  Optional plot title.

## Value

A ggplot2 object.

## Examples

``` r
set.seed(1)
mat <- matrix(rnorm(400), nrow = 40,
  dimnames = list(paste0("g", 1:40), paste0("c", 1:10)))
sc <- score_gene_set(paste0("g", 1:40), mat)
plot_gene_scores(sc, top_n = 10)
```
