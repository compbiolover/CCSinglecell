# Learn integration weights from the data

Learns how much weight to give each metric / omics layer when blending
their gene rankings, instead of grid-searching with
[`optimize_weights()`](https://compbiolover.github.io/CCSinglecell/reference/optimize_weights.md).
The default `"pca"` method is unsupervised and dependency-free: it runs
a principal component analysis on the gene-by-metric score matrix and
takes the first principal component — the dominant axis of shared
variation across metrics — as the integration axis. Each metric's weight
is its (absolute) loading on that axis, normalised to sum to 1. Metrics
that co-vary with the shared signal get more weight; a flat or
idiosyncratic metric gets less.

## Usage

``` r
learn_weights(rankings, method = c("pca"))
```

## Arguments

- rankings:

  A **named** list of named numeric vectors (one per metric / omics
  layer), as consumed by
  [`combine_rankings()`](https://compbiolover.github.io/CCSinglecell/reference/combine_rankings.md).

- method:

  Integration method. Currently `"pca"` (unsupervised first principal
  component).

## Value

A named numeric vector of non-negative weights summing to 1, one per
metric (in the order of `rankings`). The proportion of variance
explained by the integration axis is attached as attribute
`"variance_explained"`.

## Details

This is a lightweight, always-available stand-in for full
latent-variable integration (MOFA) and supervised multi-block selection
(DIABLO); see `ROADMAP.md` for those planned backends.

## Examples

``` r
r1 <- c(g1 = 0.4, g2 = 0.3, g3 = 0.2, g4 = 0.1)
r2 <- c(g1 = 0.35, g2 = 0.30, g3 = 0.25, g4 = 0.10) # correlated with r1
r3 <- c(g1 = 0.1, g2 = 0.4, g3 = 0.1, g4 = 0.4)     # different structure
learn_weights(list(mad = r1, switchde = r2, mirna = r3))
#>       mad  switchde     mirna 
#> 0.3592453 0.3696385 0.2711162 
#> attr(,"variance_explained")
#> [1] 0.7737834
```
