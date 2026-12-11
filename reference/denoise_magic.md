# Denoise single-cell RNA-seq data with MAGIC

Applies the MAGIC (Markov Affinity-based Graph Imputation of Cells)
algorithm to denoise a single-cell expression matrix.

## Usage

``` r
denoise_magic(
  expression_matrix,
  seed = 123L,
  knn = 10L,
  solver = "approximate",
  n_jobs = 1L
)
```

## Arguments

- expression_matrix:

  Numeric matrix with genes as rows and cells as columns.

- seed:

  Integer random seed for reproducibility (default 123).

- knn:

  Integer number of nearest neighbours (default 10).

- solver:

  Character; `"approximate"` (default) or `"exact"`.

- n_jobs:

  Integer number of parallel jobs (default 1).

## Value

A list with two elements:

- denoised:

  Numeric matrix (genes x cells) of denoised values.

- gene_metadata:

  Data frame with `gene_short_name` column, suitable for Monocle3 cell
  data set construction.

## Examples

``` r
if (FALSE) { # \dontrun{
result <- denoise_magic(raw_counts)
denoised_mat <- result$denoised
} # }
```
