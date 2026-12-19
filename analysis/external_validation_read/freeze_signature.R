#!/usr/bin/env Rscript
# Freeze the published TCGA-READ model as platform-independent weights:
# weight = published coefficient x SD of the gene in the TCGA-READ training data.
# Same rule as analysis/external_validation/freeze_signature.R (COAD).
# Run from the repository root after `git lfs pull --include="inst/legacy/Data/*.rds"`.
L <- "inst/legacy/Data/"
sig <- read.csv(paste0(L, "cc_singlecell_mms_read_coefs_at_top_combo_and_index.csv"))[, 2:3]
names(sig) <- c("gene", "coef_raw")
tcga <- readRDS(paste0(L, "read_df_finished.rds"))
colnames(tcga) <- gsub("/", ".", colnames(tcga), fixed = TRUE)
stopifnot(nrow(sig) == 52L, all(sig$gene %in% colnames(tcga)))
sig$tcga_sd <- vapply(sig$gene, function(g) stats::sd(tcga[[g]]), numeric(1))
sig$weight <- sig$coef_raw * sig$tcga_sd
sig <- sig[order(-abs(sig$weight)), ]
write.csv(sig, "analysis/external_validation_read/signature_52.csv", row.names = FALSE)
