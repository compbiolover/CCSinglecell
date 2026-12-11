# Calculate Median Absolute Deviation (MAD) gene rankings

Ranks genes by their expression variability across cells using the
median absolute deviation. Higher MAD indicates more variable
expression.

## Usage

``` r
calculate_mad(expression_matrix, normalize = TRUE)
```

## Arguments

- expression_matrix:

  Numeric matrix with genes as rows and cells as columns, or a
  `SummarizedExperiment` / `SingleCellExperiment` (see
  [`as_expression_matrix()`](https://compbiolover.github.io/CCSinglecell/reference/as_expression_matrix.md)).
  Must have row names (gene identifiers).

- normalize:

  Logical; if `TRUE` (default), scores are normalized to sum to 1.

## Value

A named numeric vector of MAD values sorted in decreasing order. If
`normalize = TRUE`, values sum to 1.

## Examples

``` r
mat <- matrix(rnorm(30), nrow = 3, dimnames = list(paste0("g", 1:3), NULL))
calculate_mad(mat)
#>        g1        g3        g2 
#> 0.3566700 0.3483162 0.2950138 
```
