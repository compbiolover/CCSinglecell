# Describe one omics layer for multi-omics scoring

Bundles an omics data object with a *metric* that turns it into a
genome-wide, per-gene ranking. Pass a list of these to
[`score_multiomics()`](https://compbiolover.github.io/CCSinglecell/reference/score_multiomics.md).
This is the extension point that lets any omics layer participate in
scoring without changing the integration core.

## Usage

``` r
omics_block(name, data, metric)
```

## Arguments

- name:

  Character label for the layer (becomes the metric's column name in the
  scored output).

- data:

  The omics data the metric consumes (e.g. an expression matrix or
  `SummarizedExperiment`, a miRNA interaction matrix, or a list of
  inputs for metrics that need several — such as
  `list(expression = ..., pseudotime = ...)`).

- metric:

  Either a built-in metric name (`"mad"`, `"mirna"`, or `"switchde"`) or
  a function taking `data` and returning a **named numeric vector** of
  gene scores (higher = more important).

## Value

An `omics_block` object.

## Examples

``` r
set.seed(1)
expr <- matrix(rpois(200, 3), nrow = 20,
  dimnames = list(paste0("g", 1:20), paste0("c", 1:10)))
blk <- omics_block("expression", expr, metric = "mad")
# A custom metric: rank genes by mean expression
blk2 <- omics_block("mean_expr", expr, metric = function(m) sort(rowMeans(m), decreasing = TRUE))
```
