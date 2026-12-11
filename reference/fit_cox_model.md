# Fit a penalized Cox proportional hazards model

Selects survival-predictive genes using elastic-net regularized Cox
regression via
[`glmnet::cv.glmnet()`](https://glmnet.stanford.edu/reference/cv.glmnet.html).

## Usage

``` r
fit_cox_model(
  cox_df,
  gene_names,
  alpha = 1,
  nfolds = 10L,
  seed = 1L,
  max_genes = NULL
)
```

## Arguments

- cox_df:

  Data frame containing gene expression columns plus
  `days_to_last_follow_up` (numeric) and `vital_status` (0/1).

- gene_names:

  Character vector of gene column names to use as predictors. Genes
  absent from `cox_df` are silently dropped.

- alpha:

  Elastic-net mixing parameter: 1 = lasso (default), 0 = ridge.

- nfolds:

  Integer number of cross-validation folds (default 10).

- seed:

  Integer random seed for reproducibility (default 1).

- max_genes:

  Maximum number of genes to include (default `NULL`, uses all).

## Value

A list with:

- cv_fit:

  The
  [`glmnet::cv.glmnet()`](https://glmnet.stanford.edu/reference/cv.glmnet.html)
  object.

- active_genes:

  Character vector of genes with non-zero coefficients.

- coefficients:

  Named numeric vector of non-zero coefficients.

## Examples

``` r
if (FALSE) { # \dontrun{
result <- fit_cox_model(patient_data, gene_names = top_genes)
result$active_genes
} # }
```
