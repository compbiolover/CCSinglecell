#!/usr/bin/env Rscript
# External validation of the published 52-gene rectal signature in GSE87211,
# exactly as fixed in PREREGISTRATION.md (section numbers refer to that file).
# Mirrors analysis/external_validation/validate.R (colon).  Run from the
# repository root:
#
#   Rscript analysis/external_validation_read/validate.R
#
# Downloads GSE87211 and its platform table from GEO into analysis/cache/ext/
# (about 90 MB), then writes tables and session information to
# analysis/external_validation_read/results/.  A few minutes.

suppressPackageStartupMessages(library(survival))
set.seed(1)
here <- "analysis/external_validation_read"
cache <- "analysis/cache/ext"
out <- file.path(here, "results")
for (d in c(cache, out)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
n_boot <- 1000L
n_random <- 1000L

fetch <- function(url, name = basename(url)) {
  dest <- file.path(cache, name)
  if (!file.exists(dest)) {
    options(timeout = 1800)
    utils::download.file(url, dest, mode = "wb")
  }
  dest
}

sig <- utils::read.csv(file.path(here, "signature_52.csv"))
stopifnot(nrow(sig) == 52L)
w_all <- stats::setNames(sig$weight, sig$gene)

# --- GSE87211 ----------------------------------------------------------------
f <- fetch("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE87nnn/GSE87211/matrix/GSE87211_series_matrix.txt.gz")
hdr <- readLines(f, n = 200L)
begin <- grep("^!series_matrix_table_begin", hdr)
field <- function(tag) {
  rows <- strsplit(hdr[startsWith(hdr, tag)], "\t")
  do.call(rbind, lapply(rows, function(r) gsub('"', "", r[-1L])))
}
gsm <- field("!Sample_geo_accession")[1L, ]
ch <- field("!Sample_characteristics_ch1")
key <- sub(": .*$", "", ch)
val <- sub("^[^:]*: ", "", ch)
get <- function(k) {
  v <- rep(NA_character_, length(gsm))
  hit <- which(key == k, arr.ind = TRUE)
  v[hit[, 2L]] <- val[hit]
  v
}
num <- function(x) suppressWarnings(as.numeric(x))
clin <- data.frame(row.names = gsm, tissue = get("tissue"),
  age = num(get("age")), time = num(get("survival time (month)")),
  event = num(get("death due to tumor")),
  time2 = num(get("disease free time (month)")),
  event2 = num(get("cancer recurrance after surgery")),
  ct = num(get("depth of invasion before rct")),
  cn = num(get("lymph node metastasis before rct")),
  cm = num(get("metastasis before rct")),
  ypn = num(get("lymph node metastasis after rct")))
clin <- clin[clin$tissue == "rectal tumor" &
  stats::complete.cases(clin[, c("age", "time", "event", "ct", "cn", "cm")]), ]
# Section 6: IV if M1, III if N1, otherwise I-II.
clin$stage <- factor(ifelse(clin$cm == 1, "IV", ifelse(clin$cn == 1, "III", "I-II")),
  levels = c("I-II", "III", "IV"))

expr <- as.matrix(utils::read.delim(f, skip = begin, row.names = 1L,
  comment.char = "!", check.names = FALSE))
a <- fetch("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL13497&targ=self&form=text&view=data",
  "GPL13497.txt")
al <- readLines(a)
annot <- utils::read.delim(text = al[seq(grep("^!platform_table_begin", al) + 1L,
  grep("^!platform_table_end", al) - 1L)], quote = "", check.names = FALSE)
symbol <- annot$GENE_SYMBOL[match(rownames(expr), annot$ID)]

# One row per gene symbol: the probe with the highest mean (section 5.2).
keep <- !is.na(symbol) & nzchar(symbol)
expr <- expr[keep, rownames(clin)]
symbol <- symbol[keep]
o <- order(-rowMeans(expr))
o <- o[!duplicated(symbol[o])]
expr <- expr[o, ]
rownames(expr) <- symbol[o]

# --- Score (section 5) -------------------------------------------------------
z <- t(scale(t(expr)))
z <- z[apply(expr, 1L, stats::sd) > 0, ]
measured <- intersect(sig$gene, rownames(z))
clin$score <- as.numeric(scale(colSums(z[measured, ] * w_all[measured])))

# Stop if the data as loaded do not match the counts fixed in the plan.
got <- c(n = nrow(clin), deaths = sum(clin$event), genes = length(measured),
  stage = as.vector(table(clin$stage)))
print(got)
stopifnot(got == c(191, 27, 40, 61, 120, 10))

# --- Analysis helpers (as for colon) -----------------------------------------
cidx <- function(y, lp) concordance(y ~ lp, reverse = TRUE)$concordance
cox_row <- function(d, analysis, var = "score", adjust = "age + stage",
                    time = "time", event = "event") {
  d <- d[stats::complete.cases(d[, c(time, event, all.vars(stats::reformulate(adjust)))]), ]
  fit <- coxph(stats::reformulate(c(adjust, var), sprintf("Surv(%s, %s)", time, event)), d)
  b <- stats::coef(fit)[[var]]
  se <- sqrt(diag(stats::vcov(fit)))[[var]]
  data.frame(analysis = analysis, cohort = "GSE87211", n = fit$n, events = fit$nevent,
    hr_per_sd = exp(b), lower = exp(b - 1.96 * se), upper = exp(b + 1.96 * se),
    p_one_sided = stats::pnorm(b / se, lower.tail = FALSE),
    p_two_sided = 2 * stats::pnorm(-abs(b / se)),
    c_score_alone = cidx(Surv(d[[time]], d[[event]]), d[[var]]))
}

# C-indices with Harrell's bootstrap optimism correction; see the colon script.
cindex_table <- function(d) {
  y <- Surv(d$time, d$event)
  x_clin <- stats::model.matrix(~ age + stage, d)[, -1L]
  x_comb <- cbind(x_clin, score = d$score)
  stat <- function(idx) {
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
  boot <- replicate(n_boot, suppressWarnings(stat(sample.int(nrow(d), replace = TRUE))))
  optimism <- rowMeans(boot[, 1L, ] - boot[, 2L, ])
  optimism["score_alone"] <- 0
  ci <- apply(boot[, 1L, ], 1L, stats::quantile, c(0.025, 0.975)) - rep(optimism, each = 2L)
  data.frame(cohort = "GSE87211", model = names(app), apparent = app, optimism = optimism,
    corrected = app - optimism, lower = ci[1L, ], upper = ci[2L, ], row.names = NULL)
}

# --- Primary analysis (section 6) --------------------------------------------
primary <- cox_row(clin, "primary: CSS ~ age + stage + score")
primary$significant <- primary$p_one_sided < 0.025
cindex <- cindex_table(clin)
delta <- cindex[cindex$model == "delta", ]
conclusion <-                                    # section 7, in its own words
  if (primary$p_two_sided < 0.05 && primary$hr_per_sd < 1) {
    "Reversal: score significantly associated in the opposite direction"
  } else if (primary$significant && delta$lower > 0) {
    "The published model transports and adds to age and stage"
  } else if (primary$significant) {
    "The score is associated with outcome, but no gain in discrimination is shown"
  } else {
    "No evidence the published model transports"
  }

# --- Secondary analyses (section 8; exploratory) -----------------------------
secondary <- rbind(
  cox_row(clin, "1: disease-free survival", time = "time2", event = "event2"),
  cox_row(clin, "2: CSS, also adjusted for ypN", adjust = "age + stage + factor(ypn)"))

y <- Surv(clin$time, clin$event)
null <- replicate(n_random, {
  g <- sample(rownames(z), length(w_all))
  cidx(y, colSums(z[g, ] * w_all))
})
obs <- cidx(y, clin$score)
random <- data.frame(cohort = "GSE87211", c_observed = obs, null_mean = mean(null),
  null_q025 = stats::quantile(null, 0.025), null_q975 = stats::quantile(null, 0.975),
  percentile = 100 * mean(null < obs), row.names = NULL)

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
