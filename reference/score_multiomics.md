# Score a gene set across an arbitrary number of omics layers

Truly multi-omics scoring: evaluate each
[`omics_block()`](https://compbiolover.github.io/CCSinglecell/reference/omics_block.md)
to a genome-wide gene ranking, then blend them into one combined score.
Unlike
[`score_gene_set()`](https://compbiolover.github.io/CCSinglecell/reference/score_gene_set.md)
(which is limited to the built-in expression / pseudotime / miRNA
metrics), this accepts any number of layers with any metrics.

## Usage

``` r
score_multiomics(genes, blocks, weights = NULL, renormalize = TRUE)
```

## Arguments

- genes:

  A character vector of gene symbols, or a path to a gene file (see
  [`read_gene_list()`](https://compbiolover.github.io/CCSinglecell/reference/read_gene_list.md)).

- blocks:

  A list of
  [`omics_block()`](https://compbiolover.github.io/CCSinglecell/reference/omics_block.md)
  objects (one per omics layer).

- weights:

  Optional per-block weights: a numeric vector (block order), the string
  `"learn"` for data-driven weights (see
  [`learn_weights()`](https://compbiolover.github.io/CCSinglecell/reference/learn_weights.md)),
  or `NULL` (default) for equal weights.

- renormalize:

  Logical; passed to
  [`score_rankings()`](https://compbiolover.github.io/CCSinglecell/reference/score_rankings.md).

## Value

A scored data frame, identical in shape to
[`score_gene_set()`](https://compbiolover.github.io/CCSinglecell/reference/score_gene_set.md)
but with one column per block.

## Examples

``` r
set.seed(1)
expr <- matrix(rpois(400, 3), nrow = 40,
  dimnames = list(paste0("g", 1:40), paste0("c", 1:10)))
mir <- matrix(sample(0:3, 120, replace = TRUE), nrow = 40,
  dimnames = list(paste0("g", 1:40), paste0("mir", 1:3)))
meth <- matrix(runif(400), nrow = 40,
  dimnames = list(paste0("g", 1:40), paste0("c", 1:10)))
blocks <- list(
  omics_block("expression", expr, "mad"),
  omics_block("mirna", mir, "mirna"),
  omics_block("methylation", meth, function(m) sort(apply(m, 1, stats::sd), decreasing = TRUE))
)
score_multiomics(paste0("g", 1:40), blocks)
#>    gene expression      mirna methylation   combined rank
#> 1   g20 0.03947368 0.02840909  0.03072371 0.03286883    1
#> 2    g3 0.02631579 0.03977273  0.03240457 0.03283103    2
#> 3   g15 0.02631579 0.05113636  0.02067172 0.03270796    3
#> 4   g36 0.03947368 0.03409091  0.01734849 0.03030436    4
#> 5   g16 0.02631579 0.04545455  0.01896471 0.03024502    5
#> 6    g7 0.02631579 0.03977273  0.02376740 0.02995197    6
#> 7   g18 0.03947368 0.02272727  0.02608049 0.02942715    7
#> 8   g21 0.02631579 0.03409091  0.02783498 0.02941389    8
#> 9   g34 0.02631579 0.03409091  0.02750974 0.02930548    9
#> 10  g29 0.02631579 0.03409091  0.02703973 0.02914881   10
#> 11  g23 0.02631579 0.03977273  0.02012793 0.02873882   11
#> 12   g6 0.02631579 0.03409091  0.02496093 0.02845588   12
#> 13  g19 0.02631579 0.02840909  0.03055121 0.02842537   13
#> 14  g11 0.02631579 0.02840909  0.03008646 0.02827045   14
#> 15  g22 0.02631579 0.03409091  0.02358140 0.02799603   15
#> 16  g40 0.02631579 0.03409091  0.02156931 0.02732534   16
#> 17  g39 0.02631579 0.03409091  0.02073929 0.02704866   17
#> 18  g30 0.03947368 0.01136364  0.02983983 0.02689238   18
#> 19   g5 0.02631579 0.02840909  0.02459778 0.02644089   19
#> 20  g13 0.02631579 0.02840909  0.02451496 0.02641328   20
#> 21  g24 0.02631579 0.02840909  0.02447393 0.02639960   21
#> 22  g27 0.02631579 0.02272727  0.02830020 0.02578109   22
#> 23   g1 0.02631579 0.02272727  0.02591111 0.02498472   23
#> 24   g2 0.02631579 0.01704545  0.03148558 0.02494894   24
#> 25  g10 0.02631579 0.01136364  0.03574140 0.02447361   25
#> 26  g17 0.02631579 0.01704545  0.02637566 0.02324564   26
#> 27  g35 0.02631579 0.02272727  0.01933242 0.02279183   27
#> 28   g4 0.02631579 0.01704545  0.02420096 0.02252074   28
#> 29  g12 0.01315789 0.02840909  0.02505358 0.02220686   29
#> 30  g31 0.02631579 0.01704545  0.01908693 0.02081606   30
#> 31  g38 0.01315789 0.02272727  0.02539184 0.02042567   31
#> 32  g26 0.01315789 0.02840909  0.01957550 0.02038083   32
#> 33  g33 0.01315789 0.01704545  0.02906212 0.01975516   33
#> 34  g14 0.01315789 0.01136364  0.03431967 0.01961373   34
#> 35  g37 0.02631579 0.01704545  0.01403754 0.01913293   35
#> 36  g28 0.01315789 0.02272727  0.01901950 0.01830156   36
#> 37   g9 0.01315789 0.01136364  0.02771949 0.01741367   37
#> 38  g25 0.02631579 0.00000000  0.02550979 0.01727519   38
#> 39   g8 0.02631579 0.00000000  0.01527676 0.01386418   39
#> 40  g32 0.01315789 0.00000000  0.02721139 0.01345643   40
```
