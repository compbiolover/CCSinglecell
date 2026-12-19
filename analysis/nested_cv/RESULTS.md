# Nested cross-validation of the paper's model selection: results

Run 2026-12-19 by `nested_cv.R`. Tables are in `results/`.

## Question

The paper chose a miRNA setting, ranking weights and gene count by the best
10-fold cross-validated C-index of a LASSO Cox model, then reported that best
value (0.7514 for TCGA-COAD, 0.8442 for TCGA-READ). A maximum taken over many
tries is biased upward. How much of the published C-index survives if the
whole selection is done without seeing the patients it is scored on?

## Method

- **Outer loop:** 5-fold cross-validation stratified by death, repeated 3 times
  (COAD) or 5 times (READ, which has fewer deaths).
- **Inner loop:** within each outer training set, the paper's procedure: fit
  every configuration with `cv.glmnet` (LASSO, `type.measure = "C"`, 10 folds)
  and keep the one with the best inner C-index.
- **Score:** Harrell's C-index of the chosen model on the outer test fold,
  which took no part in choosing it.
- **Grid:** the legacy search covered about 600,000 configurations (every miRNA
  setting × 121 weight pairs × 59 gene counts). That is too many to nest, so a
  random sample was searched (40 for COAD, 100 for READ), always including the
  published configuration. All configurations in a grid share the same inner
  folds.
- **Self-check:** on all the data, with the legacy fold draw, the published
  configurations give exactly 0.7514 and 0.8442. The script stops otherwise.

## Results

| | COAD | READ |
|---|---|---|
| Patients / deaths | 501 / 108 | 165 / 26 |
| Configurations searched | 40 | 100 |
| Published C-index | 0.751 | 0.844 |
| Best inner C-index of the configuration chosen in each outer fold | 0.695 | 0.819 |
| **Held-out C-index of the chosen model (nested CV)** | **0.618 (SE 0.024)** | **0.618 (SE 0.020)** |
| Held-out C-index averaged over every configuration searched | 0.592 | 0.571 |
| Held-out C-index of the published configuration | 0.684 | 0.590 |
| External validation, score alone (frozen weights) | 0.555, 0.581 | 0.481 |

Ranges over outer folds: COAD 0.45 to 0.76 (2 of 15 folds below 0.5); READ
0.44 to 0.81 (4 of 25 below 0.5).

## Interpretation

- **Most of the published C-index was selection optimism.** Run honestly, the
  procedure gives about 0.62 in both cancers: 0.13 below the published value for
  COAD and 0.23 below for READ. The gap is larger for READ because its search
  was larger and its data smaller (26 deaths).
- **This understates the paper's gap.** The searches here are 40 and 100
  configurations, against about 600,000 in the paper. A bigger search has more
  room to overfit, so the paper's own procedure is unlikely to do better than
  0.62 on new patients.
- **Selection adds little.** The chosen model beats the average configuration
  by only 0.03 (COAD) and 0.05 (READ). For READ, the inner loop picked 19
  different configurations across 25 folds and never the published one: the
  inner C-index is mostly noise.
- **The COAD published configuration is a partial exception.** It was chosen in
  7 of 15 outer folds and scores 0.684 on held-out folds, above the nested
  estimate. That number is not a fair test: the configuration was itself found
  by searching all of TCGA-COAD, test folds included. Still, it fits the
  external validation, where the colon signature's direction replicated and
  the rectal one did not.
- **The honest TCGA estimates agree with the external validations.** Nested CV
  gives 0.62. The frozen signatures in independent cohorts give 0.56 to 0.58
  for colon and 0.48 for rectum, with platform changes and missing genes
  costing a little more. The published 0.75 and 0.84 are the outliers.
- **For context:** in the TCGA colorectal cohort of `analysis/tcga_null.R`, age and stage alone reach a C-index of about 0.67
  (`analysis/results/headline.csv`), above any of these signatures.

## Limitations

- The grid is a random sample of the paper's, not the whole of it, and only
  LASSO (alpha = 1, the paper's final choice) is searched. The paper also
  searched alpha and the single-score variants (miRNA + MAD, miRNA + SDE).
- With about 5 deaths per READ test fold, single-fold C-indices are very noisy.
  The mean over 25 folds is more stable (SE 0.020), but repeat means still
  range from 0.54 to 0.66.
- The C-index is the score alone, without age and stage. Adding the score to
  age and stage is tested in `analysis/tcga_null.R` and the external
  validations.

## Reproducing

```
git lfs pull --include="inst/legacy/Data/*.rds"
Rscript analysis/nested_cv/nested_cv.R read    # about 40 minutes on 4 cores
Rscript analysis/nested_cv/nested_cv.R coad    # about 2.5 hours on 4 cores
```

Each grid is cached in `analysis/cache/nested_cv/`, so an interrupted run
resumes where it stopped.
