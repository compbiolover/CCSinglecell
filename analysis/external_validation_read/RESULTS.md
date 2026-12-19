# External validation of the published CCsc rectal signature: results

Analysis run 2026-12-19 by `validate.R`, following `PREREGISTRATION.md`, which
was committed and pushed before any expression or outcome data were analysed.
Tables are in `results/`.

## Summary

The published 52-gene TCGA-READ model, applied with frozen weights, does not
predict survival in GSE87211, an independent cohort of 191 rectal cancers. The
hazard ratio is slightly below 1, the score alone has a C-index of 0.48 (chance
is 0.50), and it does no better than the same weights put on random genes.
Unlike the colon signature, the rectal signature does not replicate.

The cohort is small (27 cancer deaths), so a modest true effect cannot be
ruled out. But the colon model's direction replicated in two cohorts, and here
not even the direction holds.

## Primary analysis

Cox model of cancer-specific survival on age, pre-treatment stage (I–II, III,
IV) and the score. 40 of 52 signature genes measured (80% of total absolute
weight).

| Cohort | Patients | Cancer deaths | HR per SD (95% CI) | One-sided p | Significant at 0.025 |
|---|---|---|---|---|---|
| GSE87211 | 191 | 27 | 0.91 (0.61–1.37) | 0.67 | no |

C-index, optimism-corrected, with 95% bootstrap intervals (1,000 resamples):

| Score alone | Age + stage | Age + stage + score | ΔC |
|---|---|---|---|
| 0.481 (0.351–0.596) | 0.555 (0.472–0.694) | 0.544 (0.472–0.689) | −0.011 (−0.036 to +0.099) |

**Pre-registered conclusion:** no evidence that the published model transports.

The confidence interval excludes a hazard ratio above 1.37 per SD. The colon
signature's effects (1.18 and 1.35) lie inside the interval, so an effect of
that size cannot be excluded; the large effect a C-index of 0.84 would imply
can.

## Secondary analyses (exploratory)

| Analysis | N / events | HR per SD (95% CI) | One-sided p |
|---|---|---|---|
| 1. Disease-free survival | 191 / 47 | 0.95 (0.70–1.29) | 0.62 |
| 2. Cancer-specific survival, also adjusted for ypN | 191 / 27 | 0.87 (0.58–1.30) | 0.75 |
| 3. Random-signature control | — | score-alone C-index 0.481 vs random 0.501 (95% range 0.368–0.633) | 39th percentile |

Disease-free survival has 47 events, the most power available here, and is
also null. In the random-signature control, 61% of random gene sets with the
same weights did better than the real signature; for colon it was 1–2%.

## Colon and rectum side by side

| | Colon (191 genes) | Rectum (52 genes) |
|---|---|---|
| Training cohort | TCGA-COAD | TCGA-READ, 165 patients, 26 deaths |
| Published C-index | 0.75 | 0.84 |
| External cohorts | GSE39582, AC-ICAM | GSE87211 |
| Adjusted HR per SD | 1.18, 1.35 (both significant) | 0.91 (not significant) |
| Score-alone C-index | 0.56, 0.58 | 0.48 |
| Beats random genes | 98.6%, 99.5% of draws | 39% of draws |

The higher published C-index for rectum did not mean a better model. With 52
genes chosen from 600 candidates on 26 deaths, the TCGA-READ fit was almost
certainly fitting noise.

## Limitations

- **Few events.** 27 cancer deaths give 80% power only for a hazard ratio of
  about 1.7 per SD.
- **Different endpoint.** The model was trained on overall survival; GSE87211
  records only death from the tumour.
- **Different samples and treatment.** GSE87211 tumours are pre-treatment
  biopsies (fresh frozen or FFPE) from patients who then had neoadjuvant
  chemoradiotherapy, unlike the TCGA resection specimens. A real signal could
  be weaker in this setting, so the failure may be partly a failure to
  transport rather than proof the TCGA model is noise.
- **Missing genes.** 12 of 52 genes (20% of weight), mostly pseudogenes, are
  not on the array.
- **Stage IV patients** (10) are all recorded as recurred, five at time 0,
  which explains why the disease-free curves start below 100%.

## Deviations from the plan

One clarification, recorded after the results. The interpretation table's
"not significant" row read "HR > 1". The observed HR is below 1 but not
significantly so (two-sided p = 0.66), which is not a reversal either. The
script reports "no evidence the published model transports" for any
non-significant result that is not a reversal, which is the plan's intent.

## Figure

`figures.R` draws this from the scored cohort.

![Cancer-specific and disease-free survival by score, split at the median](figures/km.png)

The median split was not pre-registered and is illustrative only; the primary
analysis uses the continuous score.
