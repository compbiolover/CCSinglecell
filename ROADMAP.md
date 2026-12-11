# CcSinglecell roadmap: toward truly end-to-end multi-omics

This document maps how `CcSinglecell` grows from a single-cell + miRNA
gene scorer into a genuine multi-omics biomarker-discovery toolkit. The
guiding principle is **integration, not enumeration**: the goal is not
to mine yet another cohort-specific signature, but to give users a
principled, interpretable pipeline that takes *any* set of omics layers
from raw data to a validated, explainable prognostic model.

The design is grounded in where the field has moved since the original
2023 paper (see *References* below): from static, prediction-based
interaction counts toward expression-anchored regulatory activity; from
hand-tuned weighted sums toward learned latent-factor and multi-block
integration; and from black-box risk scores back toward per-feature
interpretability.

## Design principles

1.  **Omics-agnostic core.** Nothing in the integration machinery should
    hard-code “MAD / switchDE / miRNA.” Any omics layer (methylation,
    CNV, proteomics, ATAC, …) plugs in as a *block* with a *metric* that
    turns it into a per-gene ranking.
2.  **Activity over annotation.** Metrics should reflect what is
    happening in the user’s samples (e.g. observed miRNA–mRNA
    anti-correlation), not just what a database predicts could happen.
3.  **Learned integration is a first-class option.** Grid-searched
    weights are the naive baseline; data-driven integration (latent
    factors, sparse multi-block) should be selectable, not bolted on.
4.  **Interpretability is required, not optional.** However
    sophisticated the backend, the package’s output stays a *ranked,
    attributable gene table*.
5.  **Rigor as a supporting layer.** External validation, bootstrap
    C-index intervals, and calibration are how we keep ourselves honest
    — a quality gate, not the headline feature.

## Phases

### Phase 0 — Gene-set scoring, visualization, CLI *(shipped, v0.2.0)*

[`score_gene_set()`](https://compbiolover.github.io/CCSinglecell/reference/score_gene_set.md),
the `ccscore` CLI, ggplot2/survminer visualizations, bundled example
data, and a working survival path.

### Phase 1 — Generalized N-omics integration core *(this PR, v0.3.0)*

- **[`omics_block()`](https://compbiolover.github.io/CCSinglecell/reference/omics_block.md)**
  — describe one omics layer + how to score it (a built-in metric name
  or any user function `data -> named gene ranking`).
- **[`score_multiomics()`](https://compbiolover.github.io/CCSinglecell/reference/score_multiomics.md)**
  — score a gene set across an arbitrary number of blocks.
- **[`score_rankings()`](https://compbiolover.github.io/CCSinglecell/reference/score_rankings.md)**
  — the generic engine: restrict rankings to a gene set, renormalize,
  blend, and emit the tidy per-metric + combined + rank table.
- **N-metric integration** —
  [`combine_rankings()`](https://compbiolover.github.io/CCSinglecell/reference/combine_rankings.md)
  and
  [`optimize_weights()`](https://compbiolover.github.io/CCSinglecell/reference/optimize_weights.md)
  are generalized from the old 2–3 metric cap to any number of layers
  (simplex weight grid).
- [`score_gene_set()`](https://compbiolover.github.io/CCSinglecell/reference/score_gene_set.md)
  becomes a thin, backward-compatible wrapper over the new core.

### Phase 2 — Regulatory-activity metrics *(next PR, v0.4.0)*

- **[`calculate_mirna_activity()`](https://compbiolover.github.io/CCSinglecell/reference/calculate_mirna_activity.md)**
  — replace the static target-count metric with an expression-anchored
  score: for each gene, aggregate the *observed* anti-correlation
  between its expression and that of its targeting cancer miRNAs across
  matched samples (a ceRNA/repression-evidence view).
- Generic adapters so methylation (gene–methylation anti-correlation)
  and CNV (copy-number–expression correlation) enter as blocks with the
  same interface.

### Phase 3a — Built-in learned integration *(shipped, v0.5.0)*

- **[`learn_weights()`](https://compbiolover.github.io/CCSinglecell/reference/learn_weights.md)**
  — learn how much to weight each metric/omics layer from the data
  instead of grid-searching with
  [`optimize_weights()`](https://compbiolover.github.io/CCSinglecell/reference/optimize_weights.md).
  The default `"pca"` method runs a PCA on the gene-by-metric score
  matrix and takes the first principal component (the dominant shared
  axis) as the integration axis; each metric’s weight is its loading on
  that axis. Dependency-free.
- Wired in everywhere as `weights = "learn"`
  ([`score_gene_set()`](https://compbiolover.github.io/CCSinglecell/reference/score_gene_set.md),
  [`score_multiomics()`](https://compbiolover.github.io/CCSinglecell/reference/score_multiomics.md),
  [`score_rankings()`](https://compbiolover.github.io/CCSinglecell/reference/score_rankings.md)).

### Phase 3b — Heavyweight integration backends *(shipped, v0.5.2)*

- **[`integrate_diablo()`](https://compbiolover.github.io/CCSinglecell/reference/integrate_diablo.md)**
  — wraps `mixOmics::block.splsda` (DIABLO, supervised sparse
  multi-block selection). Learns directly from the raw omics blocks
  against a response and exposes the learned loadings as a single
  per-gene (and per-miRNA) attribution ranking that plugs straight into
  [`score_rankings()`](https://compbiolover.github.io/CCSinglecell/reference/score_rankings.md).
  Gated behind `Suggests: mixOmics`.
- **[`integrate_mofa()`](https://compbiolover.github.io/CCSinglecell/reference/integrate_mofa.md)**
  — wraps `MOFA2::run_mofa` (unsupervised latent factors). Needs no
  outcome; pools the learned per-view factor weights into the same
  per-gene attribution ranking. Gated behind `Suggests: MOFA2` and a
  Python `mofapy2` backend (via `reticulate`; auto-discovers a
  `r-mofapy2` virtualenv, or `use_basilisk = TRUE`).
  `learn_weights(method = "pca")` remains the dependency-free
  unsupervised stand-in when the Python backend is unavailable.

### Phase 4 — Rigorous survival evaluation *(shipped, v0.6.0)*

- **[`validate_survival()`](https://compbiolover.github.io/CCSinglecell/reference/validate_survival.md)**
  — the honesty harness: fits a Cox model on the signature, reports a
  bootstrap C-index (via
  **[`cindex_ci()`](https://compbiolover.github.io/CCSinglecell/reference/cindex_ci.md)**)
  **always beside a clinical-only baseline** and the two combined,
  supports train → external (held-out) evaluation, and emits a
  calibration table at a time horizon
  (**[`plot_calibration()`](https://compbiolover.github.io/CCSinglecell/reference/plot_calibration.md)**
  draws predicted-vs-observed).
- **[`cv_validate_survival()`](https://compbiolover.github.io/CCSinglecell/reference/cv_validate_survival.md)**
  — the well-powered version: repeated k-fold CV with penalized
  (elastic-net) Cox, selecting-and-shrinking the signature inside each
  fold, reporting the paired `combined − clinical` C-index gain with a
  percentile interval and win-rate.
- Applied to TCGA-COAD/READ with `analysis/tcga_null.R` (n=317, 68
  events, 10×5-fold): age+stage alone give C≈0.67; an elastic-net over
  **1,800 mRNA+miRNA features adds ΔC = −0.005 \[−0.033, +0.010\]**,
  i.e. nothing beyond clinical. (An earlier run reported n=350, 78
  events and ΔC = −0.001; its script was not kept, so the figures here
  are the reproducible ones.)

### Phase 4b — Interrogating the null *(this PR, v0.6.1)*

Phase 4 produced an honest null (ΔC ≈ 0 for genomics over clinical). A
null is only useful if you can say *why* it happened — no signal, or no
power? These diagnostics answer that, each reusing the
[`cv_validate_survival()`](https://compbiolover.github.io/CCSinglecell/reference/cv_validate_survival.md)
engine so the verdicts are directly comparable: -
**[`assess_null()`](https://compbiolover.github.io/CCSinglecell/reference/assess_null.md)**
— a permutation test for the `combined − clinical` increment. It
permutes **only the genomic block** (leaving the clinical ↔︎ outcome
signal and the fold structure intact), so it isolates the increment
genomics claims to add and returns a one-sided empirical p-value. This
separates “no signal” from “signal too small to matter here.” -
**[`power_curve()`](https://compbiolover.github.io/CCSinglecell/reference/power_curve.md)**
— a semi-synthetic detectable-effect analysis. Preserving the real
clinical predictor, *n*, and event rate, it injects a synthetic
prognostic feature of known strength and measures how often the harness
recovers a positive gain, reporting the **minimum detectable effect** at
a target power. The null becomes *bounded*, not merely absent. -
**[`learning_curve()`](https://compbiolover.github.io/CCSinglecell/reference/learning_curve.md)**
— out-of-fold C-index vs training-set size. A still- rising `combined`
curve marks a **power-limited** null (a larger cohort could yet expose a
gain); a plateau marks a **signal-limited** one. Usually the most
convincing single figure that a null is real. - Companion plots:
[`plot_null_assessment()`](https://compbiolover.github.io/CCSinglecell/reference/plot_null_assessment.md),
[`plot_power_curve()`](https://compbiolover.github.io/CCSinglecell/reference/plot_power_curve.md),
[`plot_learning_curve()`](https://compbiolover.github.io/CCSinglecell/reference/plot_learning_curve.md).

The takeaway: the TCGA-COAD/READ null isn’t a dead end for the pipeline,
it’s a *calibrated* result. Reporting it with a permutation p-value, a
detectable-effect floor, and a learning curve is a defensible scientific
contribution — and the same machinery flags the moment a future cohort
or endpoint *does* clear the bar.

### Phase 5 — Deep integration + interpretability *(v0.7.0)*

- Optional autoencoder embedding of the joined omics → Cox head (via
  `reticulate`), with SHAP-style per-gene attributions so the model
  stays explainable. Gated behind `Suggests`.

### Phase 6 — Single-cell multi-omics *(v0.8.0)*

- Extend the trajectory logic (switchDE) to paired single-cell
  modalities (RNA + ATAC / protein via 10x Multiome / CITE-seq),
  integrating with established single-cell methods (WNN, MOFA+, GLUE)
  for multi-omic pseudotime.

## References (state of the field, from PubMed)

- Deep-learning multi-omics integration with interpretability (Shapley
  values): CustOmics, <https://doi.org/10.1371/journal.pcbi.1010921>
- Autoencoder multi-omics → survival subtypes across 12 cancers:
  ProgCAE, <https://doi.org/10.1093/bib/bbad196>
- mRNA+miRNA+methylation autoencoder, C-index 0.748: melanoma risk
  subtypes, <https://doi.org/10.1007/s00432-023-05358-x>
- Foundational autoencoder multi-omics survival model (Garmire lab),
  PMID 29888072 (PMC5961799)
- ceRNA (lncRNA–miRNA–mRNA) prognostic modeling in colorectal cancer:
  <https://doi.org/10.3389/fimmu.2023.1279789>
- Multi-omics regulatory networks + centrality for biomarker discovery:
  PLBINs, <https://doi.org/10.3390/cells12010101>
- Bayesian multi-omics integration for prognosis (review):
  <https://doi.org/10.21873/cgp.20298>

*Article facts above are from PubMed; method toolkits named without a
DOI (MOFA+, DIABLO/mixOmics, SNF, Seurat WNN, GLUE) are established
software referenced from general knowledge.*
