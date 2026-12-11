# Command-line interface for gene scoring

Programmatic entry point behind the `ccscore` command-line tool (see
`inst/bin/ccscore`). Parses arguments, runs the requested analysis, and
writes tables and plots to an output directory. Exposed as a function so
the CLI logic is unit-testable.

## Usage

``` r
run_cli(args = commandArgs(trailingOnly = TRUE))
```

## Arguments

- args:

  Character vector of command-line arguments (defaults to
  [`commandArgs()`](https://rdrr.io/r/base/commandArgs.html) with
  `trailingOnly = TRUE`).

## Value

Invisibly, a list of the paths written (or `NULL` for help).

## Details

Supported commands:

- `score`:

  Score a gene set against an expression matrix and write `scores.csv`
  plus ranking and contribution plots.

- `survival`:

  Fit a penalised Cox model on a gene set, compute risk scores, and
  write `risk_scores.csv` plus a Kaplan-Meier plot.

## Examples

``` r
if (FALSE) { # \dontrun{
run_cli(c("score",
  "--genes", "genes.csv",
  "--expression", "expr.csv",
  "--out", "results"))
} # }
```
