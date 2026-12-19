# CcSinglecell

[![R-CMD-check](https://github.com/compbiolover/CCSinglecell/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/compbiolover/CCSinglecell/actions/workflows/R-CMD-check.yaml)
[![License: GPL
v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://github.com/compbiolover/CCSinglecell/blob/main/LICENSE)

An R package for ranking genes from single-cell RNA-seq and miRNA data,
and for testing whether the resulting signatures predict colorectal
cancer survival better than clinical variables do. It grew out of:

> Andrew Willems, Nicholas Panchy, and Tian Hong. Using Single-Cell RNA
> Sequencing and MicroRNA Targeting Data to Improve Colorectal Cancer
> Survival Prediction. (2023) *Cells* 12(2):228

The paper’s original scripts and data are kept unchanged in
[`inst/legacy/`](https://github.com/compbiolover/CCSinglecell/tree/main/inst/legacy).
`Rscript analysis/recover_coad_model.R` and
`Rscript analysis/recover_read_model.R` regenerate the paper’s final
TCGA-COAD and TCGA-READ models from them and check each against the
published C-index and gene lists.

## Does a genomic signature beat age and stage? On TCGA, no.

In TCGA-COAD/READ (317 patients, 68 deaths), age and tumour stage alone
reach an out-of-fold C-index of 0.67. Adding an elastic-net signature
chosen from 1,800 mRNA and miRNA features does not improve on that.

| Feature set | Features | Signature C | Clinical C | Combined C | ΔC (combined − clinical) |
|----|----|----|----|----|----|
| mRNA + miRNA | 1,800 | 0.509 | 0.669 | 0.664 | −0.005 \[−0.033, +0.010\] |
| mRNA only | 1,500 | 0.505 | 0.669 | 0.660 | −0.009 \[−0.043, +0.004\] |
| miRNA only | 300 | 0.515 | 0.669 | 0.655 | −0.014 \[−0.070, +0.001\] |

C-indices are means over 10 repeats of 5-fold cross-validation, with the
signature selected inside each training fold; brackets are the 2.5–97.5%
range across repeats.

![Histogram of the C-index gain from 100 randomly re-aligned genomic
blocks, with the observed gain marked inside the distribution (p =
0.94)](https://raw.githubusercontent.com/compbiolover/CCSinglecell/main/analysis/figures/permutation.png)

Three diagnostics qualify that result:

- **Permutation test.** The observed gain is no larger than the gain
  from a genomic block randomly re-aligned to patients (p = 0.94, 100
  permutations).
- **Power.** A synthetic prognostic feature planted among the 1,800
  candidates was not recovered at any strength tested, up to a hazard
  ratio of about 1.65 per standard deviation. With 68 deaths, a search
  over this many features could miss a real signal of that size.
- **Learning curve.** The combined model’s C-index stays flat
  (0.65–0.66) as the training set grows from 127 to 317 patients.

So there is no evidence that these features add prognostic value beyond
age and stage, and this cohort is too small to rule out a moderate
effect hidden in a feature set this wide. A smaller, pre-specified
signature or a larger cohort is the next test.

### Reproduce it

``` sh
Rscript analysis/tcga_null.R
```

The script downloads open-access TCGA tables from [UCSC
Xena](https://xenabrowser.net/), builds the cohort, and rewrites
everything in
[`analysis/results/`](https://github.com/compbiolover/CCSinglecell/tree/main/analysis/results)
and
[`analysis/figures/`](https://github.com/compbiolover/CCSinglecell/tree/main/analysis/figures).
It takes about two and a half hours on 4 cores;
`QUICK=1 Rscript analysis/tcga_null.R` is a few-minute smoke run.

## Does the published signature hold up in new cohorts? Partly.

The paper’s 191-gene colon model was tested with frozen weights in two
independent cohorts, under a [plan committed before the
analysis](https://github.com/compbiolover/CCSinglecell/blob/main/analysis/external_validation/PREREGISTRATION.md).
Adjusted for age and stage, a higher score means worse overall survival
in both: hazard ratio per SD 1.18 (95% CI 1.02–1.36) in GSE39582 (574
patients) and 1.35 (1.13–1.61) in AC-ICAM (348 patients). The effect is
small and does not measurably improve the C-index over age and stage,
and the score alone reaches 0.56 to 0.58 against the 0.75 published.
[Full
results](https://github.com/compbiolover/CCSinglecell/blob/main/analysis/external_validation/RESULTS.md);
`Rscript analysis/external_validation/validate.R` reproduces them.

## Installation

``` r

# install.packages("remotes")
remotes::install_github("compbiolover/CcSinglecell")
```

## Quick start

``` r

library(CcSinglecell)

ext   <- function(f) system.file("extdata", f, package = "CcSinglecell")
expr  <- as.matrix(read.csv(ext("example_expression.csv"), row.names = 1, check.names = FALSE))
mirna <- as.matrix(read.csv(ext("example_mirna.csv"),      row.names = 1, check.names = FALSE))
genes <- read_gene_list(ext("example_genes.csv"))

scores <- score_gene_set(genes, expr, mirna_matrix = mirna)
plot_gene_scores(scores, top_n = 15)
```

`expr` can also be a `SummarizedExperiment` or `SingleCellExperiment`;
the `logcounts` assay is used when present (see
[`as_expression_matrix()`](https://compbiolover.github.io/CCSinglecell/reference/as_expression_matrix.md)).

To test a signature against a clinical baseline:

``` r

cv_validate_survival(cohort, predictors = signature_genes, clinical = c("age", "stage"))
```

## What the package does

- **Gene ranking**:
  [`score_gene_set()`](https://compbiolover.github.io/CCSinglecell/reference/score_gene_set.md)
  blends expression variability (MAD), switch-like dynamics along
  pseudotime (switchDE) and miRNA targeting.
  [`score_multiomics()`](https://compbiolover.github.io/CCSinglecell/reference/score_multiomics.md)
  extends this to any number of omics layers, with weights that are
  fixed, grid-searched
  ([`optimize_weights()`](https://compbiolover.github.io/CCSinglecell/reference/optimize_weights.md))
  or learned
  ([`learn_weights()`](https://compbiolover.github.io/CCSinglecell/reference/learn_weights.md),
  [`integrate_diablo()`](https://compbiolover.github.io/CCSinglecell/reference/integrate_diablo.md),
  [`integrate_mofa()`](https://compbiolover.github.io/CCSinglecell/reference/integrate_mofa.md)).
- **Survival modelling**:
  [`fit_cox_model()`](https://compbiolover.github.io/CCSinglecell/reference/fit_cox_model.md),
  [`calculate_risk_scores()`](https://compbiolover.github.io/CCSinglecell/reference/calculate_risk_scores.md),
  [`plot_km_curve()`](https://compbiolover.github.io/CCSinglecell/reference/plot_km_curve.md).
- **Validation**:
  [`validate_survival()`](https://compbiolover.github.io/CCSinglecell/reference/validate_survival.md)
  and
  [`cv_validate_survival()`](https://compbiolover.github.io/CCSinglecell/reference/cv_validate_survival.md)
  compare a signature with a clinical-only model out of sample,
  including leave-one-cohort-out folds.
- **Null diagnostics**:
  [`assess_null()`](https://compbiolover.github.io/CCSinglecell/reference/assess_null.md),
  [`power_curve()`](https://compbiolover.github.io/CCSinglecell/reference/power_curve.md)
  and
  [`learning_curve()`](https://compbiolover.github.io/CCSinglecell/reference/learning_curve.md),
  each with a plot function.

Walkthroughs:
[`vignette("scoring-genes")`](https://compbiolover.github.io/CCSinglecell/articles/scoring-genes.md)
and
[`vignette("integration-and-validation")`](https://compbiolover.github.io/CCSinglecell/articles/integration-and-validation.md).
Plans are in
[`ROADMAP.md`](https://compbiolover.github.io/CCSinglecell/ROADMAP.md).

## Score a gene set from the command line

The package installs an executable `ccscore`:

``` sh
# locate it
Rscript -e 'cat(system.file("bin", "ccscore", package = "CcSinglecell"))'

# score genes -> scores.csv + ranking/contribution plots
ccscore score \
  --genes      example_genes.csv \
  --expression example_expression.csv \
  --mirna      example_mirna.csv \
  --out        results/

# survival stratification -> risk_scores.csv + Kaplan-Meier plot
ccscore survival \
  --genes    example_genes.csv \
  --survival example_survival.csv \
  --out      results/

ccscore --help
```

## Project organization

    CcSinglecell/
    ├── R/                  # Package functions (scoring, modeling, validation, plotting, CLI)
    ├── man/                # Documentation (generated by roxygen2)
    ├── vignettes/          # Usage tutorials
    ├── tests/testthat/     # Unit tests
    ├── analysis/           # Reproducible TCGA analysis: script, results, figures
    ├── data-raw/           # Script that generates the bundled example data
    ├── inst/
    │   ├── bin/ccscore     # Command-line tool
    │   ├── extdata/        # Small example data (expression, miRNA, survival, genes)
    │   └── legacy/         # Original paper code + data (in the repository, not installed)
    ├── DESCRIPTION
    └── NAMESPACE
