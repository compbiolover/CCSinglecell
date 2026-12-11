#!/usr/bin/env Rscript
# External validation of the published 191-gene colon signature, exactly as
# fixed in PREREGISTRATION.md (section numbers below refer to that file).
# Run from the repository root:
#
#   Rscript analysis/external_validation/validate.R
#
# Downloads GSE39582 (GEO) and AC-ICAM (cBioPortal datahub) into
# analysis/cache/ext/ (about 250 MB), then writes tables and session
# information to analysis/external_validation/results/.  About 15 minutes.

suppressPackageStartupMessages(library(survival))
set.seed(1)
here <- "analysis/external_validation"
cache <- "analysis/cache/ext"
out <- file.path(here, "results")
for (d in c(cache, out)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
n_boot <- 1000L
n_random <- 1000L

fetch <- function(url) {
  dest <- file.path(cache, basename(url))
  if (!file.exists(dest)) {
    options(timeout = 1800)
    utils::download.file(url, dest, mode = "wb")
  }
  dest
}

sig <- utils::read.csv(file.path(here, "signature_191.csv"))
stopifnot(nrow(sig) == 191L)
w_all <- stats::setNames(sig$weight, sig$gene)
# Tables 1 and 3 of the paper are the genes with HR > 2 or HR < 0.5.
table_genes <- sig$gene[abs(sig$coef_raw) > log(2)]
stopifnot(length(table_genes) == 25L)

# One row per gene symbol: the row with the highest mean (section 5.2).
collapse <- function(m, symbol) {
  keep <- !is.na(symbol) & nzchar(symbol)
  m <- m[keep, , drop = FALSE]
  symbol <- symbol[keep]
  o <- order(-rowMeans(m))
  o <- o[!duplicated(symbol[o])]
  m <- m[o, , drop = FALSE]
  rownames(m) <- symbol[o]
  m
}

# --- GSE39582 ----------------------------------------------------------------
f <- fetch("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE39nnn/GSE39582/matrix/GSE39582_series_matrix.txt.gz")
hdr <- readLines(f, n = 200L)
begin <- grep("^!series_matrix_table_begin", hdr)
field <- function(tag) {
  rows <- strsplit(hdr[startsWith(hdr, tag)], "\t")
  do.call(rbind, lapply(rows, function(r) gsub('"', "", r[-1L])))
}
gsm <- field("!Sample_geo_accession")[1L, ]
ch <- field("!Sample_characteristics_ch1")       # cells are "key: value"
key <- sub(": .*$", "", ch)
val <- sub("^[^:]*: ", "", ch)
get <- function(k) {                              # keys are matched per cell
  v <- rep(NA_character_, length(gsm))
  hit <- which(key == k, arr.ind = TRUE)
  v[hit[, 2L]] <- val[hit]
  v
}
num <- function(x) suppressWarnings(as.numeric(x))
g_clin <- data.frame(row.names = gsm,
  age = num(get("age.at.diagnosis (year)")), stage = num(get("tnm.stage")),
  time = num(get("os.delay (months)")), event = num(get("os.event")),
  time2 = num(get("rfs.delay")), event2 = num(get("rfs.event")),
  mmr = get("mmr.status"))
g_clin$mmr[!g_clin$mmr %in% c("pMMR", "dMMR")] <- NA
# Non-tumoral samples carry no stage, so the stage filter removes them (section 3).
g_clin <- g_clin[stats::complete.cases(g_clin[, c("age", "stage", "time", "event")]) &
  g_clin$stage %in% 1:4, ]

g_expr <- as.matrix(utils::read.delim(f, skip = begin, row.names = 1L,
  comment.char = "!", check.names = FALSE))
a <- fetch("https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz")
al <- readLines(a)
annot <- utils::read.delim(text = al[seq(grep("^!platform_table_begin", al) + 1L, length(al))],
  quote = "", comment.char = "!", check.names = FALSE)
# A probe annotated to several genes ("A///B") counts for each of them; this is
# the rule that gives the plan's 181 measured genes.
symbol <- strsplit(annot[match(rownames(g_expr), annot$ID), "Gene symbol"], "///", fixed = TRUE)
probe <- rep(seq_along(symbol), lengths(symbol))
g_expr <- collapse(g_expr[probe, rownames(g_clin)], unlist(symbol))

# --- AC-ICAM -----------------------------------------------------------------
tgz <- fetch("https://datahub.assets.cbioportal.org/coad_silu_2022.tar.gz")
if (!dir.exists(file.path(cache, "coad_silu_2022"))) utils::untar(tgz, exdir = cache)
ac <- file.path(cache, "coad_silu_2022")
p <- utils::read.delim(file.path(ac, "data_clinical_patient.txt"), comment.char = "#")
s <- utils::read.delim(file.path(ac, "data_clinical_sample.txt"), comment.char = "#")
p <- merge(p, s[s$SAMPLE_TYPE == "Primary Tumor", c("PATIENT_ID", "SAMPLE_ID")])
a_clin <- data.frame(row.names = p$SAMPLE_ID,
  age = num(p$AGE_AT_DX), stage = num(p$AJCC_PATH_STAGE),
  time = num(p$OS_MONTHS), event = num(sub(":.*", "", p$OS_STATUS)),
  time2 = num(p$PFS_MONTHS), event2 = num(sub(":.*", "", p$PFS_STATUS)))
a_clin <- a_clin[stats::complete.cases(a_clin[, c("age", "stage", "time", "event")]) &
  a_clin$stage %in% 1:4, ]
x <- utils::read.delim(file.path(ac, "data_mrna_seq_expression.txt"), check.names = FALSE)
a_expr <- as.matrix(x[, intersect(colnames(x), rownames(a_clin))])
a_clin <- a_clin[colnames(a_expr), ]
# Deviation 1: the deposited values are already on a log2 scale, so they are
# used as deposited.  The plan's literal log2(x + 1) is run as a check below.
a_expr <- collapse(a_expr, x$Hugo_Symbol)

# --- Score (section 5) -------------------------------------------------------
zscore <- function(m) {
  z <- t(scale(t(m)))
  z[apply(m, 1L, stats::sd) > 0, , drop = FALSE]
}
score <- function(z, w) {
  g <- intersect(names(w), rownames(z))
  as.numeric(scale(colSums(z[g, , drop = FALSE] * w[g])))
}
cohorts <- list(
  GSE39582 = list(clin = g_clin, z = zscore(g_expr)),
  `AC-ICAM` = list(clin = a_clin, z = zscore(a_expr)))
measured <- lapply(cohorts, function(co) intersect(sig$gene, rownames(co$z)))
common <- Reduce(intersect, measured)
for (nm in names(cohorts)) {
  cohorts[[nm]]$clin$score <- score(cohorts[[nm]]$z, w_all)
  cohorts[[nm]]$clin$score_table <- score(cohorts[[nm]]$z, w_all[table_genes])
  cohorts[[nm]]$clin$score_common <- score(cohorts[[nm]]$z, w_all[common])
}
cohorts$`AC-ICAM`$clin$score_literal <- score(zscore(log2(a_expr + 1)), w_all)

# The plan fixed the patient and death counts before any outcome analysis; stop
# if the data as loaded here do not match them.  AC-ICAM gene coverage is higher
# than the plan's 163 (deviation 2), so it is checked against the value found.
got <- sapply(cohorts, function(co) c(n = nrow(co$clin), deaths = sum(co$clin$event)))
got <- rbind(got, genes = lengths(measured))
stopifnot(
  got[, "GSE39582"] == c(574, 193, 181), got[, "AC-ICAM"] == c(348, 156, 169),
  length(common) == 165L)
print(got)

# --- Analysis helpers --------------------------------------------------------
# Cox model of the score adjusted for `adjust`; one row of results.
cox_row <- function(d, analysis, cohort, var = "score", adjust = "age + factor(stage)",
                    time = "time", event = "event") {
  d <- d[stats::complete.cases(d[, c(time, event, all.vars(stats::reformulate(adjust)))]), ]
  fit <- coxph(stats::reformulate(c(adjust, var), sprintf("Surv(%s, %s)", time, event)), d)
  b <- stats::coef(fit)[[var]]
  se <- sqrt(diag(stats::vcov(fit)))[[var]]
  data.frame(analysis = analysis, cohort = cohort, n = fit$n, events = fit$nevent,
    hr_per_sd = exp(b), lower = exp(b - 1.96 * se), upper = exp(b + 1.96 * se),
    p_one_sided = stats::pnorm(b / se, lower.tail = FALSE),
    p_two_sided = 2 * stats::pnorm(-abs(b / se)),
    c_score_alone = cidx(Surv(d[[time]], d[[event]]), d[[var]]))
}
cidx <- function(y, lp) concordance(y ~ lp, reverse = TRUE)$concordance

# C-indices with Harrell's bootstrap optimism correction.  The interval is the
# percentile interval of the bootstrap estimates shifted by the optimism.  The
# score alone is not fitted here, so it has no optimism.
cindex_table <- function(d, cohort) {
  y <- Surv(d$time, d$event)
  x_clin <- stats::model.matrix(~ age + factor(stage), d)[, -1L]
  x_comb <- cbind(x_clin, score = d$score)
  stat <- function(idx) {                        # fit on idx; evaluate on idx and on all
    one <- function(x) {
      b <- stats::coef(coxph(y[idx] ~ x[idx, ]))
      b[is.na(b)] <- 0
      c(cidx(y[idx], x[idx, ] %*% b), cidx(y, x %*% b))
    }
    cl <- one(x_clin)
    cb <- one(x_comb)
    rbind(score_alone = c(cidx(y[idx], d$score[idx]), cidx(y, d$score)),
      clinical = cl, combined = cb, delta = cb - cl)
  }
  app <- stat(seq_len(nrow(d)))[, 1L]
  boot <- replicate(n_boot, stat(sample.int(nrow(d), replace = TRUE)))
  optimism <- rowMeans(boot[, 1L, ] - boot[, 2L, ])
  optimism["score_alone"] <- 0
  ci <- apply(boot[, 1L, ], 1L, stats::quantile, c(0.025, 0.975)) - rep(optimism, each = 2L)
  data.frame(cohort = cohort, model = names(app), apparent = app, optimism = optimism,
    corrected = app - optimism, lower = ci[1L, ], upper = ci[2L, ], row.names = NULL)
}

# --- Primary analysis (section 6) --------------------------------------------
primary <- do.call(rbind, lapply(names(cohorts), function(nm)
  cox_row(cohorts[[nm]]$clin, "primary: OS ~ age + stage + score", nm)))
primary$p_holm <- stats::p.adjust(primary$p_one_sided, "holm")
primary$significant <- primary$p_holm < 0.025
cindex <- do.call(rbind, lapply(names(cohorts), function(nm)
  cindex_table(cohorts[[nm]]$clin, nm)))

delta <- cindex[cindex$model == "delta", ]
conclusion <-                                    # section 7, in its own words
  if (any(primary$p_two_sided < 0.05 & primary$hr_per_sd < 1)) {
    "Reversal: score significantly associated in the opposite direction"
  } else if (all(primary$significant) && all(delta$lower > 0)) {
    "The published model transports and adds to age and stage"
  } else if (all(primary$significant)) {
    "Score significant in both cohorts but a Delta-C interval includes 0 (case not listed in the plan)"
  } else if (any(primary$significant)) {
    "Partial, cohort-dependent evidence; reported as not established"
  } else {
    "The published model does not transport"
  }

# --- Secondary analyses (section 8; exploratory, unadjusted p-values) --------
G <- cohorts$GSE39582$clin
A <- cohorts$`AC-ICAM`$clin
both <- function(label, ...) rbind(
  cox_row(G, label, "GSE39582", ...), cox_row(A, label, "AC-ICAM", ...))
secondary <- rbind(
  cox_row(G, "1: relapse-free survival", "GSE39582", time = "time2", event = "event2"),
  cox_row(A, "1: progression-free survival", "AC-ICAM", time = "time2", event = "event2"),
  cox_row(G, "2: OS, also adjusted for MMR status", "GSE39582",
    adjust = "age + factor(stage) + mmr"),
  # The score is the full-cohort score, not re-standardised in the subset.
  cox_row(G[G$stage %in% 2:3, ], "3: OS, stage II-III only", "GSE39582"),
  cox_row(A[A$stage %in% 2:3, ], "3: OS, stage II-III only", "AC-ICAM"),
  both("4: OS, the 25 table genes only", var = "score_table"),
  both(sprintf("5: OS, the %d genes measured in both", length(common)), var = "score_common"),
  cox_row(A, "deviation 1 check: primary model, plan's literal log2(x + 1)", "AC-ICAM",
    var = "score_literal"))

# 6: the 191 frozen weights on randomly chosen measured genes.
random <- do.call(rbind, lapply(names(cohorts), function(nm) {
  co <- cohorts[[nm]]
  y <- Surv(co$clin$time, co$clin$event)
  null <- replicate(n_random, {
    g <- sample(rownames(co$z), length(w_all))
    cidx(y, colSums(co$z[g, ] * w_all))
  })
  obs <- cidx(y, co$clin$score)
  data.frame(cohort = nm, c_observed = obs, null_mean = mean(null),
    null_q025 = stats::quantile(null, 0.025), null_q975 = stats::quantile(null, 0.975),
    percentile = 100 * mean(null < obs), row.names = NULL)
}))

# --- Output ------------------------------------------------------------------
utils::write.csv(primary, file.path(out, "primary.csv"), row.names = FALSE)
utils::write.csv(cindex, file.path(out, "cindex.csv"), row.names = FALSE)
utils::write.csv(secondary, file.path(out, "secondary.csv"), row.names = FALSE)
utils::write.csv(random, file.path(out, "random_signature.csv"), row.names = FALSE)
writeLines(conclusion, file.path(out, "conclusion.txt"))
writeLines(utils::capture.output(utils::sessionInfo()), file.path(out, "sessionInfo.txt"))
options(width = 200)
print(primary, digits = 3)
print(cindex, digits = 3)
print(secondary, digits = 3)
print(random, digits = 3)
cat("\nPre-registered conclusion:", conclusion, "\n")
