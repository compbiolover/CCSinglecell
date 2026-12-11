# Calculate patient risk scores from Cox model coefficients

Binarises gene expression relative to per-gene medians, weights by
coefficient sign, and sums across genes to produce a risk score per
patient. Patients are then stratified into "high" and "low" risk groups.

## Usage

``` r
calculate_risk_scores(cox_df, active_genes, coefficients)
```

## Arguments

- cox_df:

  Data frame with gene expression columns plus `days_to_last_follow_up`
  and `vital_status`.

- active_genes:

  Character vector of gene names selected by the Cox model.

- coefficients:

  Named numeric vector of Cox model coefficients (same order / names as
  `active_genes`).

## Value

A data frame with columns:

- risk_score:

  Numeric sum of binarised expression x coefficient sign.

- risk_group:

  `"high"` or `"low"` relative to the median absolute risk.

- vital_status:

  From `cox_df`.

- time:

  Survival time from `cox_df`.

## Examples

``` r
if (FALSE) { # \dontrun{
scores <- calculate_risk_scores(patient_data, model$active_genes, model$coefficients)
table(scores$risk_group)
} # }
```
