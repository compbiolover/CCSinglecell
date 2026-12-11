# Scoring a set of genes

`CcSinglecell` grew out of a colorectal-cancer study that ranked genes
by combining three signals — expression variability (MAD), switch-like
dynamics along a pseudotime trajectory (switchDE), and cancer-miRNA
targeting — and then tested how well the top genes stratified patient
survival. This vignette shows how to score an arbitrary set of genes and
visualize the result, either from R or from the command line.

``` r

library(CcSinglecell)
```

## Example data

The package ships small, synthetic example files under `inst/extdata/`:

``` r

ext <- function(f) system.file("extdata", f, package = "CcSinglecell")

expr  <- as.matrix(read.csv(ext("example_expression.csv"), row.names = 1, check.names = FALSE))
mirna <- as.matrix(read.csv(ext("example_mirna.csv"), row.names = 1, check.names = FALSE))
genes <- read_gene_list(ext("example_genes.csv"))

dim(expr)
#> [1] 200  60
head(genes)
#> [1] "TP53"   "KRAS"   "APC"    "SMAD4"  "PIK3CA" "BRAF"
```

## Score a gene set

[`score_gene_set()`](https://compbiolover.github.io/CCSinglecell/reference/score_gene_set.md)
computes each available metric genome-wide, restricts to the genes you
asked about, and blends them into a single `combined` score. With only
an expression matrix you get MAD scoring; add a miRNA matrix (and/or a
pseudotime vector) to bring in the other metrics.

``` r

scores <- score_gene_set(genes, expr, mirna_matrix = mirna)
head(scores)
#>     gene        mad      mirna   combined rank
#> 1   SOX9 0.09090909 0.05415162 0.07253036    1
#> 2  AXIN2 0.05454545 0.06137184 0.05795865    2
#> 3 CDKN2A 0.05454545 0.05415162 0.05434854    3
#> 4   KRAS 0.05454545 0.04332130 0.04893338    4
#> 5  VEGFA 0.04848485 0.04693141 0.04770813    5
#> 6    MYC 0.06666667 0.01805054 0.04235860    6
attr(scores, "weights")
#>   mad mirna 
#>   0.5   0.5
```

## Visualize the scores

``` r

plot_gene_scores(scores, top_n = 15)
```

![](scoring-genes_files/figure-html/plot-scores-1.png)

The stacked contribution plot shows how much each metric drives each
gene’s combined score:

``` r

plot_score_contributions(scores, top_n = 15)
```

![](scoring-genes_files/figure-html/plot-contrib-1.png)

## Scoring across arbitrary omics layers

[`score_gene_set()`](https://compbiolover.github.io/CCSinglecell/reference/score_gene_set.md)
handles the built-in expression / pseudotime / miRNA metrics. To
integrate *any* number of omics layers — including your own scoring
functions — use
[`score_multiomics()`](https://compbiolover.github.io/CCSinglecell/reference/score_multiomics.md)
with one
[`omics_block()`](https://compbiolover.github.io/CCSinglecell/reference/omics_block.md)
per layer. Each block pairs a data object with a metric, which is either
a built-in name (`"mad"`, `"mirna"`, `"mirna_activity"`, `"switchde"`)
or a function mapping the data to a named gene ranking.

``` r

# Treat the example expression matrix as a second "pseudo-omics" layer scored by
# a custom metric (per-gene standard deviation) to illustrate the interface.
blocks <- list(
  omics_block("variability", expr, "mad"),
  omics_block("mirna", mirna, "mirna"),
  omics_block("dispersion", expr, function(m) sort(apply(m, 1, sd), decreasing = TRUE))
)
mo <- score_multiomics(genes, blocks)
head(mo)
#>     gene variability      mirna dispersion   combined rank
#> 1   SOX9  0.09090909 0.05415162 0.06104227 0.06870100    1
#> 2  AXIN2  0.05454545 0.06137184 0.05293550 0.05628427    2
#> 3 CDKN2A  0.05454545 0.05415162 0.05909956 0.05593221    3
#> 4   KRAS  0.05454545 0.04332130 0.05436098 0.05074258    4
#> 5  VEGFA  0.04848485 0.04693141 0.04805854 0.04782493    5
#> 6   LGR5  0.03636364 0.03610108 0.06662023 0.04636165    6
```

The combining machinery
([`combine_rankings()`](https://compbiolover.github.io/CCSinglecell/reference/combine_rankings.md),
[`optimize_weights()`](https://compbiolover.github.io/CCSinglecell/reference/optimize_weights.md))
is no longer capped at three metrics, so methylation, CNV, or proteomics
layers plug in the same way. See `ROADMAP.md` for the planned
learned-integration and regulatory-activity backends.

### Learning the weights

Instead of equal weights or a grid search, `weights = "learn"` lets the
data choose the blend via
[`learn_weights()`](https://compbiolover.github.io/CCSinglecell/reference/learn_weights.md):
a PCA on the gene-by-metric score matrix weights each layer by its
loading on the dominant shared axis of variation.

``` r

learned <- score_multiomics(genes, blocks, weights = "learn")
attr(learned, "weights")
#> variability       mirna  dispersion 
#>   0.3621530   0.2744358   0.3634112 
#> attr(,"variance_explained")
#> [1] 0.7675621
```

### Expression-anchored miRNA activity

The bundled `example_mirna.csv` is a *predicted* interaction map (how
many cancer miRNAs are annotated to target each gene).
[`calculate_mirna_activity()`](https://compbiolover.github.io/CCSinglecell/reference/calculate_mirna_activity.md)
goes further: given matched miRNA and gene expression, it scores genes
by the *observed* anti-correlation with their targeting miRNAs —
repression you can actually see in the samples, rather than annotation
alone.

``` r

mirna_expr <- as.matrix(read.csv(ext("example_mirna_expression.csv"),
  row.names = 1, check.names = FALSE))
target <- as.matrix(read.csv(ext("example_mirna.csv"),
  row.names = 1, check.names = FALSE))
gene_expr <- as.matrix(read.csv(ext("example_expression.csv"),
  row.names = 1, check.names = FALSE))

activity <- calculate_mirna_activity(mirna_expr, gene_expr, target)
head(activity)
#>       SOX9     CDKN2A       TP53      VEGFA      MKI67       KRAS 
#> 0.12864842 0.09488921 0.09447652 0.07718310 0.07403636 0.05969357
```

Drop it into a multi-omics run as its own block:

``` r

block <- omics_block(
  "mirna_activity",
  list(mirna_expr = mirna_expr, gene_expr = gene_expr, target_matrix = target),
  "mirna_activity"
)
head(score_multiomics(genes, list(omics_block("variability", gene_expr, "mad"), block)))
#>     gene variability mirna_activity   combined rank
#> 1   SOX9  0.09090909     0.15631421 0.12361165    1
#> 2 CDKN2A  0.05454545     0.11529510 0.08492028    2
#> 3   TP53  0.04848485     0.11479366 0.08163925    3
#> 4  VEGFA  0.04848485     0.09378130 0.07113307    4
#> 5  MKI67  0.04848485     0.08995786 0.06922135    5
#> 6    MYC  0.06666667     0.06236631 0.06451649    6
```

## From the command line

The same workflow is available as a `ccscore` executable installed with
the package:

``` sh
ccscore score \
  --genes      example_genes.csv \
  --expression example_expression.csv \
  --mirna      example_mirna.csv \
  --out        results/
```

This writes `results/scores.csv`, `results/gene_scores.png`, and
`results/score_contributions.png`. Find the installed script with:

``` r

system.file("bin", "ccscore", package = "CcSinglecell")
```

## Optional: survival stratification

If you also have a survival data frame (patients in rows;
gene-expression columns plus `days_to_last_follow_up` and
`vital_status`), you can fit a penalized Cox model on the gene set and
draw a Kaplan-Meier curve. This mirrors the paper’s primary result.

``` r

cox_df <- read.csv(ext("example_survival.csv"), row.names = 1, check.names = FALSE)
model  <- fit_cox_model(cox_df, gene_names = genes)
#> Warning in .resolve_control(control = control, nvars = nvars, deprecated =
#> list(thresh = if (!missing(thresh)) thresh, : Passing 'maxit' to glmnet() is
#> deprecated. Use control = list(maxit = ...) instead.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
#> Warning: Starting in glmnet 5.1, the default Cox tie-handling method will
#> change from 'breslow' to 'efron' (matching survival::coxph). To silence this
#> message and lock in the v5.0 default, pass cox.ties = 'breslow' explicitly. To
#> preview the v5.1 behavior, pass cox.ties = 'efron'.
risk   <- calculate_risk_scores(cox_df, model$active_genes, model$coefficients)
plot_km_curve(risk, title = "Example cohort")
#> Ignoring unknown labels:
#> • colour : "Risk group"
```

![](scoring-genes_files/figure-html/survival-1.png)

The equivalent command is:

``` sh
ccscore survival --genes example_genes.csv --survival example_survival.csv --out results/
```
