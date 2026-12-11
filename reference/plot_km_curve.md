# Plot a Kaplan-Meier survival curve for risk groups

Wraps
[`survminer::ggsurvplot()`](https://rdrr.io/pkg/survminer/man/ggsurvplot.html)
to draw the paper's primary result: how well a risk score stratifies
patients into high- and low-risk groups. This consumes the output of
[`calculate_risk_scores()`](https://compbiolover.github.io/CCSinglecell/reference/calculate_risk_scores.md).

## Usage

``` r
plot_km_curve(
  risk_df,
  title = NULL,
  pval = TRUE,
  conf_int = TRUE,
  risk_table = TRUE,
  palette = c("#E7B800", "#2E9FDF")
)
```

## Arguments

- risk_df:

  A data frame with `time`, `vital_status`, and `risk_group` columns (as
  returned by
  [`calculate_risk_scores()`](https://compbiolover.github.io/CCSinglecell/reference/calculate_risk_scores.md)).

- title:

  Optional plot title.

- pval:

  Logical; annotate the log-rank p-value (default `TRUE`).

- conf_int:

  Logical; draw confidence bands (default `TRUE`).

- risk_table:

  Logical; add a numbers-at-risk table (default `TRUE`).

- palette:

  Colours for the high/low risk groups.

## Value

A `ggsurvplot` object (a list containing a ggplot2 plot).

## Examples

``` r
if (FALSE) { # \dontrun{
risk <- calculate_risk_scores(patient_df, model$active_genes, model$coefficients)
plot_km_curve(risk, title = "TCGA-COAD")
} # }
```
