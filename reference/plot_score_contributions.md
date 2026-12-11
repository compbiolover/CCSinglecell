# Plot per-metric score contributions

Draws a stacked bar chart showing how much each metric (MAD, switchDE,
miRNA) contributes to the combined score of the top genes. Contributions
are the per-metric score multiplied by that metric's weight, so the bars
sum to the combined score.

## Usage

``` r
plot_score_contributions(
  scores,
  top_n = 20,
  title = "Score contributions by metric"
)
```

## Arguments

- scores:

  A data frame returned by
  [`score_gene_set()`](https://compbiolover.github.io/CCSinglecell/reference/score_gene_set.md).
  Uses the `"weights"` and `"metrics"` attributes attached by that
  function.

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
mir <- matrix(sample(0:3, 120, replace = TRUE), nrow = 40,
  dimnames = list(paste0("g", 1:40), paste0("mir", 1:3)))
sc <- score_gene_set(paste0("g", 1:40), mat, mirna_matrix = mir)
plot_score_contributions(sc, top_n = 10)
```
