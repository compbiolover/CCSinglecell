#!/usr/bin/env Rscript
# Regenerate the final TCGA-COAD LASSO-Cox model reported in Willems, Panchy &
# Hong (2023, Cells 12:228) from the inputs kept in inst/legacy, and write the
# coefficient table that inst/legacy/paper.Rmd reads but that was never
# committed.  Run from the repository root (about a minute):
#
#   git lfs pull --include="inst/legacy/Data/*.rds"
#   Rscript analysis/recover_coad_model.R
#
# The grid point was not recorded in the paper or the legacy code.  It was found
# by refitting every weight combination for the two miRNA settings the legacy
# script names and keeping the one that reproduces the published C-index, the
# active-gene count and Tables 1 and 3.  The steps below mirror
# inst/legacy/Code/cox_model.R and model_optimizer.R, including their quirks.

suppressPackageStartupMessages({library(glmnet); library(survival)})
L <- "inst/legacy/Data/"
out <- paste0(L, "cc_singlecell_mms_ideal_mirna_fig_s3_coefs.csv")
if (file.size(paste0(L, "coad_df_finished.rds")) < 1e6) {
  stop("inst/legacy/Data/*.rds are Git LFS pointers; run the git lfs pull above first")
}

# Recovered settings
mirna_setting <- "700_810"                      # miRNAs _ targets per miRNA
w <- c(mirna = 0.9, mad = 0.1, sde = 0.2)       # legacy grid: mirna + mad = 1, sde free
gene_num <- 2500

mad <- readRDS(paste0(L, "mad_colon_and_rectal_cancer.rds"))
sde <- readRDS(paste0(L, "sde_colon_and_rectal_cancer.rds"))
load(paste0(L, "mirna_heatmap_inputs/COAD/", mirna_setting, "_targets.RData"))  # mirna.ranking
cox_df <- readRDS(paste0(L, "coad_df_finished.rds"))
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

# Self-check against the paper: C-index, Figure S5 gene count, Tables 1 and 3
table1 <- c("ZNF705D", "UNC5D", "TP53TG3D", "ST6GALNAC3", "RSPH10B", "KCNC1", "HS6ST3",
  "FAM182A", "FABP7", "DNAJC5G", "ABCA13", "OPCML", "RFPL3S")
table3 <- c("AJAP1", "SLC24A5", "CACNG8", "C1orf229", "GRAMD4P3", "ICOS", "HAP1", "TENM2",
  "AC079612.1", "AL133373.1", "BSND", "RS1")
hr <- exp(coefs)
stopifnot(
  "C-index differs from the published 0.7514" = cindex == 0.7514,
  "active gene count differs from the published 191" = length(coefs) == 191L,
  "hazard ratio > 2 genes differ from Table 1" = setequal(names(hr)[hr > 2], table1),
  "hazard ratio < 0.5 genes differ from Table 3" = setequal(names(hr)[hr < 0.5], table3)
)

# Same layout as the legacy fitter's output, so paper.Rmd reads it unchanged
write.csv(cbind(active_genes = names(coefs), Active.Coefficients = unname(coefs)), file = out)
message("Matches the paper: C-index ", cindex, ", ", length(coefs), " active genes. Wrote ", out)
