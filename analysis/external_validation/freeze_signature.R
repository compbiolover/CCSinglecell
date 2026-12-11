#!/usr/bin/env Rscript
# Freeze the published TCGA-COAD model as platform-independent weights:
# weight = published coefficient x SD of the gene in the TCGA-COAD training data.
# Run from the repository root after `git lfs pull --include="inst/legacy/Data/*.rds"`.
L <- "inst/legacy/Data/"
sig <- read.csv(paste0(L, "cc_singlecell_mms_ideal_mirna_fig_s3_coefs.csv"))[, 2:3]
names(sig) <- c("gene", "coef_raw")
tcga <- readRDS(paste0(L, "coad_df_finished.rds"))
colnames(tcga) <- gsub("/", ".", colnames(tcga), fixed = TRUE)
stopifnot(nrow(sig) == 191L, all(sig$gene %in% colnames(tcga)))
sig$tcga_sd <- vapply(sig$gene, function(g) stats::sd(tcga[[g]]), numeric(1))
sig$weight <- sig$coef_raw * sig$tcga_sd
sig <- sig[order(-abs(sig$weight)), ]
write.csv(sig, "analysis/external_validation/signature_191.csv", row.names = FALSE)
