# Coerce expression input to a plain numeric matrix

The scoring functions work on a genes-by-cells numeric matrix. This
accepts the Bioconductor containers that data usually arrives in — a
`SummarizedExperiment` or `SingleCellExperiment` — and extracts one
assay as that matrix. Plain matrices pass through untouched, so every
function that takes an expression matrix also takes these objects.

## Usage

``` r
as_expression_matrix(x, assay = NULL)
```

## Arguments

- x:

  A numeric matrix, or a `SummarizedExperiment` / `SingleCellExperiment`
  (needs the SummarizedExperiment package).

- assay:

  Assay name or index to extract. Defaults to `"logcounts"` when
  present, otherwise the first assay.

## Value

A numeric matrix with features as rows and cells/samples as columns.

## Examples

``` r
mat <- matrix(rnorm(30), nrow = 3, dimnames = list(paste0("g", 1:3), NULL))
identical(as_expression_matrix(mat), mat)
#> [1] TRUE
```
