# Read a gene set from a vector or file

Flexible reader that turns a variety of inputs into a plain character
vector of gene symbols. Accepts an in-memory character vector, a
newline-delimited text file, or the two-column CSV format used by the
original paper (a row-index column plus a gene column named `x`).

## Usage

``` r
read_gene_list(x)
```

## Arguments

- x:

  One of:

  a character vector

  :   Returned as-is after trimming and de-duplication.

  a path to a `.csv` file

  :   If a column named `x` exists (the legacy format written by
      [`write.csv()`](https://rdrr.io/r/utils/write.table.html)), that
      column is used; otherwise the first non-index column is used.

  a path to a `.txt` file

  :   Read as one gene per line.

## Value

A character vector of unique gene symbols (order preserved).

## Examples

``` r
read_gene_list(c("TP53", "KRAS", "BRAF"))
#> [1] "TP53" "KRAS" "BRAF"
if (FALSE) { # \dontrun{
read_gene_list("inst/extdata/example_genes.csv")
} # }
```
