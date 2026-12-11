# Calculate miRNA interaction gene rankings

Builds a gene ranking based on the number of cancer-associated miRNA
interactions per gene. Uses a pre-computed interaction matrix (genes x
miRNAs) where each cell counts the number of targeting interactions.

## Usage

``` r
calculate_mirna(mirna_matrix, normalize = TRUE)
```

## Arguments

- mirna_matrix:

  A numeric matrix or data frame with genes as rows and miRNAs as
  columns, where values represent interaction counts. Typically produced
  by querying TargetScan for cancer-associated miRNAs.

- normalize:

  Logical; if `TRUE` (default), scores are normalized to sum to 1.

## Value

A named numeric vector of miRNA interaction scores sorted in decreasing
order. If `normalize = TRUE`, values sum to 1.

## Examples

``` r
mat <- matrix(c(3, 0, 1, 2, 1, 0), nrow = 3,
  dimnames = list(c("TP53", "KRAS", "BRAF"), c("miR-1", "miR-2")))
calculate_mirna(mat)
#>      TP53      KRAS      BRAF 
#> 0.7142857 0.1428571 0.1428571 
```
