#!/usr/bin/env Rscript
# Regenerate the final TCGA-READ LASSO-Cox model reported in Willems, Panchy &
# Hong (2023, Cells 12:228) from the inputs kept in inst/legacy, and write the
# coefficient table that inst/legacy/paper.Rmd reads (Figs 2d and 4b) but that
# was never committed.  Run from the repository root (under a minute):
#
#   git lfs pull --include="inst/legacy/Data/*.rds"
#   Rscript analysis/recover_read_model.R
#
# The miRNA setting is the best cell of the committed READ grid search
# (read_grid_search_data.csv: 300_310, C-index 0.8442) and the gene count is the
# 600 paper.Rmd Step 30 uses.  The weights were not recorded; refitting all 121
# combinations at that setting, only miRNA 0.6 / MAD 0.4 / SDE 0.8 reproduces
# the published C-index.  Same steps as analysis/recover_coad_model.R.

suppressPackageStartupMessages({library(glmnet); library(survival)})
L <- "inst/legacy/Data/"
out <- paste0(L, "cc_singlecell_mms_read_coefs_at_top_combo_and_index.csv")
if (file.size(paste0(L, "read_df_finished.rds")) < 1e6) {
  stop("inst/legacy/Data/*.rds are Git LFS pointers; run the git lfs pull above first")
}

# Recovered settings
mirna_setting <- "300_310"                      # miRNAs _ targets per miRNA
w <- c(mirna = 0.6, mad = 0.4, sde = 0.8)       # legacy grid: mirna + mad = 1, sde free
gene_num <- 600

mad <- readRDS(paste0(L, "mad_colon_and_rectal_cancer.rds"))
sde <- readRDS(paste0(L, "sde_colon_and_rectal_cancer.rds"))
load(paste0(L, "mirna_heatmap_inputs/READ/", mirna_setting, "_targets.RData"))  # mirna.ranking
cox_df <- readRDS(paste0(L, "read_df_finished.rds"))
colnames(cox_df) <- gsub("/", ".", colnames(cox_df), fixed = TRUE)

# Weighted sum of the three normalised rankings; genes missing from one score 0 there
genes <- unique(c(names(mirna.ranking), names(mad), names(sde)))
score <- function(r) { v <- r[genes]; v[is.na(v)] <- 0; unname(v) }
ranking <- setNames(score(mirna.ranking) * w[["mirna"]] + score(mad) * w[["mad"]] +
  score(sde) * w[["sde"]], genes)
ranking <- ranking[order(ranking, decreasing = TRUE)]

set.seed(1)
predictors <- intersect(gsub("-", ".", head(names(ranking), gene_num), fixed = TRUE),
  colnames(cox_df))
x <- model.matrix(as.formula(paste("~", paste(predictors, collapse = "+"))), cox_df)
y <- Surv(time = cox_df$days.to.last.follow.up, event = cox_df$vital.status)
invisible(sample(1:10, size = length(y), replace = TRUE))   # legacy draws an unused fold id; keeps the RNG in step
cv <- cv.glmnet(x, y, nfolds = 10, type.measure = "C", maxit = 100000, family = "cox", alpha = 1)
fit <- glmnet(x, y, family = "cox", maxit = 100000)
co <- coef(fit, s = cv$lambda.min)
active <- which(as.logical(co) != 0)
coefs <- setNames(co[active], rownames(co)[active])
cindex <- round(cv$cvm[cv$index[1]], 4)

# Self-check against the paper: C-index, Figure S3b gene count, Figure 4b genes
# (the paper drops TRIM60 from Fig 4b because its hazard ratio is infinite)
fig4b_up <- c("GRAMD4P2", "ENPP7P6", "UMODL1", "ZNF425", "PPIAP16", "FMO1", "LGSN",
  "DGKB", "RN7SKP203", "MFAP3L", "PLXNA4", "DUSP26", "C4A", "MAP3K6", "CD274",
  "PCMTD1P3", "TRIM60")
fig4b_down <- c("WDR87", "KCNJ6", "FAM182A", "GCNT1P1", "HNRNPA1P40", "ZNF23", "SLC2A14",
  "PCDH11X", "RASSF9", "MBLAC2", "RGS12", "ACAN", "SLC35F1", "PKHD1", "C17orf77", "MEG3",
  "KCNQ3", "DAP3P2", "SLC44A5")
hr <- exp(coefs)
stopifnot(
  "C-index differs from the published 0.8442" = cindex == 0.8442,
  "active gene count differs from the published 52" = length(coefs) == 52L,
  "hazard ratio > 2 genes differ from Fig 4b" = setequal(names(hr)[hr > 2], fig4b_up),
  "hazard ratio < 0.5 genes differ from Fig 4b" = setequal(names(hr)[hr < 0.5], fig4b_down)
)

# Same layout as the legacy fitter's output, so paper.Rmd reads it unchanged
write.csv(cbind(active_genes = names(coefs), Active.Coefficients = unname(coefs)), file = out)
message("Matches the paper: C-index ", cindex, ", ", length(coefs), " active genes. Wrote ", out)
