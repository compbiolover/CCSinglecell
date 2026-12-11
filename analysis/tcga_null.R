#!/usr/bin/env Rscript
# Reproduce the TCGA-COAD/READ result: does an mRNA + miRNA signature add
# prognostic value beyond age + stage?  Run from the repository root:
#
#   Rscript analysis/tcga_null.R
#
# Downloads open-access TCGA tables from the UCSC Xena hub (cached in
# analysis/cache/), then writes tables to analysis/results/ and figures to
# analysis/figures/.  Takes about two and a half hours on 4 cores; set QUICK=1 for a
# few-minute smoke run (results from a QUICK run are not meaningful).

suppressPackageStartupMessages({
  if (requireNamespace("CcSinglecell", quietly = TRUE)) library(CcSinglecell)
  else pkgload::load_all(".", quiet = TRUE)
  library(ggplot2)
})
quick <- nzchar(Sys.getenv("QUICK"))
for (d in c("cache", "results", "figures")) dir.create(file.path("analysis", d), showWarnings = FALSE)

# --- Data --------------------------------------------------------------------
xena <- function(path) {
  dest <- file.path("analysis/cache", gsub("/", "_", path))
  if (!file.exists(dest)) {
    options(timeout = 600)
    utils::download.file(paste0("https://tcga.xenahubs.net/download/", path), dest, mode = "wb")
  }
  dest
}
read_matrix <- function(path) {            # features x samples, log2 scale
  as.matrix(utils::read.delim(xena(path), row.names = 1L, check.names = FALSE))
}
top_mad <- function(m, k) {                # unsupervised filter: no outcome used
  m <- m[rowMeans(is.na(m)) == 0, , drop = FALSE]
  m[names(utils::head(calculate_mad(m, normalize = FALSE), k)), , drop = FALSE]
}

mrna <- read_matrix("TCGA.COADREAD.sampleMap/HiSeqV2.gz")
mir_c <- read_matrix("TCGA.COAD.sampleMap/miRNA_HiSeq_gene.gz")
mir_r <- read_matrix("TCGA.READ.sampleMap/miRNA_HiSeq_gene.gz")
shared <- intersect(rownames(mir_c), rownames(mir_r))
mirna <- cbind(mir_c[shared, ], mir_r[shared, ])
mirna[is.na(mirna)] <- 0                   # Xena codes undetected miRNAs as NA
surv <- utils::read.delim(xena("survival/COADREAD_survival.txt"), row.names = 1L)
clin <- utils::read.delim(xena("TCGA.COADREAD.sampleMap/COADREAD_clinicalMatrix"),
  row.names = 1L, quote = "")

# Primary tumours (barcode suffix -01) with every layer present.
ids <- Reduce(intersect, list(colnames(mrna), colnames(mirna), rownames(surv), rownames(clin)))
ids <- ids[grepl("-01$", ids)]
stage <- clin[ids, "pathologic_stage"]
stage <- nchar(gsub("[^IV]", "", sub("Stage ", "", stage)))   # I..III -> 1..3
stage[grepl("IV", clin[ids, "pathologic_stage"])] <- 4

mrna <- top_mad(mrna[, ids], 1500L)
mirna <- top_mad(mirna[, ids], 300L)
rownames(mrna) <- paste0("mrna_", make.names(rownames(mrna)))
rownames(mirna) <- paste0("mir_", make.names(rownames(mirna)))

d <- data.frame(time = surv[ids, "OS.time"], event = surv[ids, "OS"],
  age = clin[ids, "age_at_initial_pathologic_diagnosis"], stage = stage,
  t(mrna), t(mirna), check.names = FALSE)
d <- d[stats::complete.cases(d[, 1:4]) & d$time > 0 & d$stage > 0, ]
clinical <- c("age", "stage")
sets <- list(`mRNA + miRNA` = c(rownames(mrna), rownames(mirna)),
  `mRNA only` = rownames(mrna), `miRNA only` = rownames(mirna))
message(sprintf("Cohort: n = %d, %d deaths", nrow(d), sum(d$event)))

# --- Run everything ----------------------------------------------------------
# One elastic-net CV pass over 1,800 features takes ~40 s, so the pieces run as
# independent forked jobs. Budgets (permutations, simulations) are set so the
# whole script finishes in about two and a half hours on 4 cores.
all_feats <- sets[[1L]]
effects <- if (quick) c(0, 0.5) else c(0, 0.1, 0.2, 0.35, 0.5)
jobs <- c(
  lapply(sets, function(p) function()
    cv_validate_survival(d, p, clinical, n_repeats = if (quick) 1L else 10L)),
  list(null = function() assess_null(d, all_feats, clinical,
    n_perm = if (quick) 4L else 100L, n_repeats = if (quick) 1L else 10L)),
  lapply(stats::setNames(effects, paste0("power_", effects)), function(e) function()
    power_curve(d, all_feats, clinical, effect_sizes = e,
      n_sim = if (quick) 2L else 10L, n_repeats = if (quick) 2L else 5L)),
  list(learning = function() learning_curve(d, all_feats, clinical,
    n_subsample = if (quick) 1L else 10L))
)
res <- parallel::mclapply(jobs, function(f) f(), mc.preschedule = FALSE,
  mc.cores = min(length(jobs), parallel::detectCores()))
failed <- vapply(res, inherits, logical(1L), what = "try-error")
if (any(failed)) stop("failed jobs: ", paste(names(res)[failed], collapse = ", "),
  "\n", res[[which(failed)[1L]]])

# Headline: genomics vs clinical under repeated CV
cv <- res[names(sets)]
print(cv[[1L]])
ci <- function(v, m) v$cindex$cindex[v$cindex$model == m]
headline <- do.call(rbind, lapply(names(cv), function(s) with(cv[[s]], data.frame(
  feature_set = s, n_features = meta$n_predictors, n = meta$n, events = sum(d$event),
  signature_c = ci(cv[[s]], "signature"), clinical_c = ci(cv[[s]], "clinical"),
  combined_c = ci(cv[[s]], "combined"),
  delta_c = delta$mean, delta_lower = delta$lower, delta_upper = delta$upper))))
utils::write.csv(headline, "analysis/results/headline.csv", row.names = FALSE)

# Why is it null?  Stitch the per-effect power jobs back into one curve (same
# minimum-detectable-effect rule as power_curve()).
na <- res$null
lc <- res$learning
pcs <- res[grepl("^power_", names(res))]
pc <- pcs[[1L]]
pc$curve <- do.call(rbind, lapply(pcs, `[[`, "curve"))
hit <- which(pc$curve$detect_rate >= pc$power_target)
pc$mde <- if (length(hit)) pc$curve$effect[min(hit)] else NA_real_
pc$mde_delta <- if (length(hit)) pc$curve$mean_delta[min(hit)] else NA_real_
print(na); print(pc); print(lc)
utils::write.csv(data.frame(observed_delta_c = na$observed, p_value = na$p_value,
  n_perm = na$meta$n_perm_ok), "analysis/results/permutation.csv", row.names = FALSE)
utils::write.csv(pc$curve, "analysis/results/power_curve.csv", row.names = FALSE)
utils::write.csv(lc$curve, "analysis/results/learning_curve.csv", row.names = FALSE)

save_fig <- function(name, plot) ggsave(file.path("analysis/figures", name), plot,
  width = 6, height = 4.5, dpi = 150)
save_fig("permutation.png", plot_null_assessment(na))
save_fig("power_curve.png", plot_power_curve(pc))
save_fig("learning_curve.png", plot_learning_curve(lc))
writeLines(utils::capture.output(utils::sessionInfo()), "analysis/results/sessionInfo.txt")
