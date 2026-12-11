# Calculate expression-anchored miRNA activity gene rankings

An expression-anchored alternative to
[`calculate_mirna()`](https://compbiolover.github.io/CCSinglecell/reference/calculate_mirna.md).
Instead of counting how many cancer miRNAs are *predicted* to target a
gene, this ranks genes by how strongly they are *observed* to be
repressed by their targeting miRNAs in the user's own samples. For each
predicted gene-miRNA interaction, the score accumulates the
anti-correlation between the gene's and the miRNA's expression across
matched samples (the classic miRNA-repression / competing-endogenous-RNA
signal). Genes whose targeting miRNAs actually move opposite to them
score highest.

## Usage

``` r
calculate_mirna_activity(
  mirna_expr,
  gene_expr,
  target_matrix,
  method = c("anticorrelation", "signed"),
  normalize = TRUE
)
```

## Arguments

- mirna_expr:

  Numeric matrix of miRNA expression (miRNAs as rows, samples as
  columns). Must have row and column names.

- gene_expr:

  Numeric matrix of gene expression (genes as rows, samples as columns).
  Must have row and column names. Samples are matched to `mirna_expr` by
  column name.

- target_matrix:

  Predicted gene-miRNA interactions (genes as rows, miRNAs as columns),
  e.g. from TargetScan for cancer-associated miRNAs. Non-zero entries
  mark candidate interactions; their magnitude is used as a weight. This
  is the same kind of matrix consumed by
  [`calculate_mirna()`](https://compbiolover.github.io/CCSinglecell/reference/calculate_mirna.md).

- method:

  Either `"anticorrelation"` (default; only repressive, i.e. negative,
  correlations contribute evidence) or `"signed"` (positive correlations
  subtract, capturing net regulatory direction).

- normalize:

  Logical; if `TRUE` (default), scores are divided by the sum of their
  absolute values. For `method = "anticorrelation"` scores are
  non-negative and therefore sum to 1; for `method = "signed"` scores
  may be negative, so they are put on a comparable scale but are not
  guaranteed to sum to 1.

## Value

A named numeric vector of miRNA-activity scores sorted in decreasing
order. When `normalize = TRUE`, non-negative (`"anticorrelation"`)
scores sum to 1; signed scores are scaled by the sum of absolute values
and may be negative.

## Examples

``` r
set.seed(1)
samples <- paste0("s", 1:20)
genes <- paste0("g", 1:5)
mirs <- paste0("mir", 1:3)
gene_expr <- matrix(rnorm(5 * 20), nrow = 5, dimnames = list(genes, samples))
mirna_expr <- matrix(rnorm(3 * 20), nrow = 3, dimnames = list(mirs, samples))
# Make g1 strongly anti-correlated with mir1
mirna_expr["mir1", ] <- -gene_expr["g1", ] + rnorm(20, sd = 0.1)
target_matrix <- matrix(1, nrow = 5, ncol = 3, dimnames = list(genes, mirs))
calculate_mirna_activity(mirna_expr, gene_expr, target_matrix)
#>         g1         g3         g5         g4         g2 
#> 0.51753908 0.16984758 0.14696086 0.08829032 0.07736215 
```
