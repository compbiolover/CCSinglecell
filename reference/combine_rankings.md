# Combine gene rankings with a weighted linear combination

Merges any number of named numeric ranking vectors using weights that
sum to 1. Genes present in any input but absent from another receive a
score of 0 for the missing metric.

## Usage

``` r
combine_rankings(rankings, weights)
```

## Arguments

- rankings:

  A list of two or more named numeric vectors (gene rankings), typically
  one per omics layer / metric.

- weights:

  Numeric vector of the same length as `rankings`. Values should be
  non-negative; they are used as-is (caller controls the constraint that
  they sum to 1).

## Value

A named numeric vector of combined scores sorted in decreasing order.

## Examples

``` r
r1 <- c(A = 0.5, B = 0.3, C = 0.2)
r2 <- c(B = 0.6, C = 0.3, D = 0.1)
combine_rankings(list(r1, r2), weights = c(0.7, 0.3))
#>    B    A    C    D 
#> 0.39 0.35 0.23 0.03 
```
