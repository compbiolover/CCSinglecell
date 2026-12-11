# Calculate SwitchDE gene rankings

Ranks genes by switch-like differential expression along pseudotime
trajectories using the switchde package (Campbell & Yau, 2017).

## Usage

``` r
calculate_switchde(
  expression_matrix,
  pseudotime,
  zero_inflated = FALSE,
  q_threshold = 0.05,
  normalize = TRUE
)
```

## Arguments

- expression_matrix:

  Numeric matrix with genes as rows and cells as columns.

- pseudotime:

  Numeric vector of pseudotime values (one per cell), or a data.frame
  with a `"Pseudotime"` column.

- zero_inflated:

  Logical; use zero-inflated model (default `FALSE`).

- q_threshold:

  Numeric; q-value cutoff for significance (default 0.05).

- normalize:

  Logical; if `TRUE` (default), scores are normalized to sum to 1.

## Value

A named numeric vector of SwitchDE k values sorted by absolute
magnitude. If `normalize = TRUE`, values are absolute and sum to 1.
Returns `numeric(0)` if no genes pass the threshold.

## References

Campbell KR, Yau C (2017). "switchde: inference of switch-like
differential expression along single-cell trajectories."
*Bioinformatics*, 33(8), 1241-1242.

## Examples

``` r
if (FALSE) { # \dontrun{
rankings <- calculate_switchde(expr_mat, pseudotime_vec)
} # }
```
