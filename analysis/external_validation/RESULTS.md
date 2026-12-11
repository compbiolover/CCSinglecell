# External validation of the published CCsc colon signature: results

Analysis run 2026-12-11 by `validate.R`, following `PREREGISTRATION.md`. Tables
are in `results/`. Three deviations, all recorded in the plan before any outcome
analysis, are listed at the end.

## Summary

The published 191-gene model, applied with frozen weights, is associated with
overall survival in both independent cohorts after adjusting for age and stage.
The effect is small, and it does not measurably improve discrimination over age
and stage. On its own the score reaches a C-index of 0.56 to 0.58, far below the
0.75 reported in the paper.

## Primary analysis

Cox model of overall survival on age, stage (I–IV) and the score. Hazard ratios
are per standard deviation of the score.

| Cohort | Patients | Deaths | Genes used | HR per SD (95% CI) | One-sided p | Holm p | Significant at 0.025 |
|---|---|---|---|---|---|---|---|
| GSE39582 | 574 | 193 | 181 | 1.18 (1.02–1.36) | 0.012 | 0.012 | yes |
| AC-ICAM | 348 | 156 | 169 | 1.35 (1.13–1.61) | 0.0004 | 0.0008 | yes |

C-index, optimism-corrected, with 95% bootstrap intervals (1,000 resamples):

| Cohort | Score alone | Age + stage | Age + stage + score | ΔC |
|---|---|---|---|---|
| GSE39582 | 0.555 (0.515–0.600) | 0.692 (0.649–0.733) | 0.690 (0.653–0.734) | −0.002 (−0.008 to +0.015) |
| AC-ICAM | 0.581 (0.530–0.628) | 0.677 (0.640–0.728) | 0.685 (0.648–0.735) | +0.008 (−0.007 to +0.034) |

## Interpretation

The plan's interpretation table did not list this outcome: the score is
significant in both cohorts, but the ΔC interval includes 0 in both. The first
row of the table ("transports and adds to age and stage") requires both, so it
is not met. The honest reading is in between:

- **The direction replicates.** A higher score means worse survival in two
  cohorts on two platforms, with no re-fitting. Random signatures built from the
  same weights do worse than the real one in 98.6% (GSE39582) and 99.5%
  (AC-ICAM) of 1,000 draws.
- **The effect is small.** In GSE39582 the hazard ratio (1.18) is below the 1.25
  the study was powered to detect.
- **No gain in discrimination is shown.** Adding the score to age and stage
  changes the C-index by less than 0.01, with intervals that include 0. The
  C-index is known to be insensitive to an added marker, so this does not
  contradict the hazard ratio; it does mean no clinical usefulness has been
  shown.
- **The published C-index was optimistic**, as expected from how it was
  obtained: 0.75 in the paper against 0.56 to 0.58 here.

## Secondary analyses (exploratory, p-values unadjusted)

| Analysis | Cohort | N / events | HR per SD (95% CI) | One-sided p |
|---|---|---|---|---|
| 1. Relapse-free survival | GSE39582 | 569 / 179 | 1.08 (0.94–1.26) | 0.14 |
| 1. Progression-free survival | AC-ICAM | 348 / 109 | 1.43 (1.16–1.77) | 0.0004 |
| 2. OS, also adjusted for mismatch-repair status | GSE39582 | 528 / 178 | 1.19 (1.02–1.39) | 0.012 |
| 3. OS, stage II–III only | GSE39582 | 478 / 148 | 1.18 (1.00–1.39) | 0.025 |
| 3. OS, stage II–III only | AC-ICAM | 232 / 90 | 1.39 (1.11–1.73) | 0.002 |
| 4. OS, the 25 genes of Tables 1 and 3 only | GSE39582 | 574 / 193 | 1.04 (0.90–1.21) | 0.28 |
| 4. OS, the 25 genes of Tables 1 and 3 only | AC-ICAM | 348 / 156 | 1.16 (0.99–1.37) | 0.038 |
| 5. OS, the 165 genes measured in both | GSE39582 | 574 / 193 | 1.21 (1.05–1.40) | 0.004 |
| 5. OS, the 165 genes measured in both | AC-ICAM | 348 / 156 | 1.34 (1.13–1.60) | 0.0005 |

Two points stand out. The 25 genes highlighted in the paper's tables carry
little of the signal; they were selected by raw coefficient size, which reflects
low expression variance and not importance. And in GSE39582 the score is not
associated with relapse-free survival, so the evidence there rests on overall
survival alone.

## Limitations

- Each gene is standardised within the cohort, so the score can rank patients
  inside a cohort but cannot be computed for a single new patient.
- 10 and 22 of the 191 genes are not usable in GSE39582 and AC-ICAM.
- Overall survival includes deaths from other causes.
- In 6 of the 1,000 GSE39582 bootstrap resamples a stage group had no deaths,
  giving unstable stage coefficients. This affects the intervals negligibly.
- The READ model from the paper is not tested.

## Deviations from the plan

Recorded in `PREREGISTRATION.md` before any outcome analysis.

1. AC-ICAM values are already on a log2 scale and are used as deposited. With
   the plan's literal log2(x + 1) the primary result is HR 1.31 (1.11–1.56),
   one-sided p = 0.0008, so the conclusion is the same.
2. AC-ICAM measures 169 signature genes, not the 163 stated in the plan.
3. A probe annotated to several genes counts for each of them.

## Figures

`figures.R` draws these from the result tables and the scored cohorts.

![Hazard ratios per SD of the score for the primary and secondary analyses](figures/forest.png)

![Overall survival by score, split at each cohort's median](figures/km.png)

The median split in the Kaplan–Meier figure was not pre-registered and is
illustrative only; the primary analysis uses the continuous score.
