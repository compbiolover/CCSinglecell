#!/usr/bin/env Rscript
# How much of the published TCGA C-index was selection optimism?  Nested
# cross-validation of the paper's own model-selection procedure.  Run from the
# repository root, after `git lfs pull --include="inst/legacy/Data/*.rds"`:
#
#   Rscript analysis/nested_cv/nested_cv.R coad    # about 2.5 hours on 4 cores; resumes if interrupted
#   Rscript analysis/nested_cv/nested_cv.R read    # about 40 minutes
#
# The paper chose a miRNA setting, ranking weights and gene count by the 10-fold
# cross-validated C-index of a LASSO Cox model (cv.glmnet, type.measure = "C")
# and reported the best value.  Here that procedure is repeated inside the
# training part of each outer fold, and the chosen model is scored on the outer
# test fold, which played no part in choosing it.
#
# The legacy grid (miRNA settings x 121 weights x 59 gene counts, about 600,000
# configurations) is too large to nest, so a random sample of it is searched,
# always including the published configuration.  A smaller grid gives less
# room to overfit, so the gap measured here is a lower bound on the paper's.

suppressPackageStartupMessages({library(glmnet); library(survival); library(parallel)})
ds <- match.arg(commandArgs(TRUE)[1], c("coad", "read"))
L <- "inst/legacy/Data/"
out <- "analysis/nested_cv/results"
cache <- "analysis/cache/nested_cv"
for (d in c(out, cache)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
cores <- max(1L, detectCores())
# N_CONFIGS and N_REPEATS shrink the run for a smoke test.
n_configs <- as.integer(Sys.getenv("N_CONFIGS", c(coad = 40, read = 100)[[ds]]))
n_outer <- 5L
n_repeats <- as.integer(Sys.getenv("N_REPEATS", c(coad = 3, read = 5)[[ds]]))

# Published configuration and C-index (analysis/recover_*_model.R).
pub <- list(
  coad = list(mirna = "700_810", w_mirna = 0.9, w_sde = 0.2, genes = 2500L, c = 0.7514),
  read = list(mirna = "300_310", w_mirna = 0.6, w_sde = 0.8, genes = 600L, c = 0.8442))[[ds]]

cox_df <- readRDS(paste0(L, ds, "_df_finished.rds"))
if (object.size(cox_df) < 1e6) stop("run the git lfs pull above first")
colnames(cox_df) <- gsub("/", ".", colnames(cox_df), fixed = TRUE)
y <- Surv(cox_df$days.to.last.follow.up, cox_df$vital.status)
n <- nrow(cox_df)
mad <- readRDS(paste0(L, "mad_colon_and_rectal_cancer.rds"))
sde <- readRDS(paste0(L, "sde_colon_and_rectal_cancer.rds"))
mirna_dir <- paste0(L, "mirna_heatmap_inputs/", toupper(ds), "/")

# --- The grid: the legacy search space, sampled -------------------------------
set.seed(2026)
settings <- sub("_targets.RData$", "", list.files(mirna_dir, "_targets.RData$"))
w_grid <- seq(0, 1, 0.1)
configs <- rbind(
  data.frame(mirna = pub$mirna, w_mirna = pub$w_mirna, w_sde = pub$w_sde, genes = pub$genes),
  data.frame(mirna = sample(settings, n_configs - 1L, TRUE),
    w_mirna = sample(w_grid, n_configs - 1L, TRUE), w_sde = sample(w_grid, n_configs - 1L, TRUE),
    genes = sample(seq(100L, 3000L, 50L), n_configs - 1L, TRUE)))

# Predictors for a configuration, exactly as analysis/recover_*_model.R builds
# them.  The rankings come from single-cell and miRNA data only, never outcome.
predictors <- function(cfg) {
  e <- new.env()
  load(paste0(mirna_dir, cfg$mirna, "_targets.RData"), envir = e)
  genes <- unique(c(names(e$mirna.ranking), names(mad), names(sde)))
  sc <- function(r) { v <- r[genes]; v[is.na(v)] <- 0; unname(v) }
  rk <- sc(e$mirna.ranking) * cfg$w_mirna + sc(mad) * (1 - cfg$w_mirna) + sc(sde) * cfg$w_sde
  top <- head(genes[order(rk, decreasing = TRUE)], cfg$genes)
  intersect(gsub("-", ".", top, fixed = TRUE), colnames(cox_df))
}
preds <- lapply(seq_len(nrow(configs)), function(i) predictors(configs[i, ]))
X <- as.matrix(cox_df[, unique(unlist(preds))])

cidx <- function(yy, lp) concordance(yy ~ lp, reverse = TRUE)$concordance
# Fit one configuration on rows `train` with inner folds `foldid`; return the
# inner CV C-index (the legacy criterion) and, if given, the C-index on `test`.
fit_one <- function(i, train, foldid, test = NULL) {
  x <- X[train, preds[[i]], drop = FALSE]
  cv <- cv.glmnet(x, y[train], foldid = foldid, type.measure = "C", family = "cox",
    alpha = 1, maxit = 100000)
  c(inner = cv$cvm[cv$index[1]],
    test = if (is.null(test)) NA else
      cidx(y[test], predict(cv, X[test, preds[[i]], drop = FALSE], s = "lambda.min")[, 1]))
}
# The caller draws foldid before forking, so every configuration in a grid is
# scored on the same inner folds.  Each grid is cached so an interrupted run resumes.
run_grid <- function(name, train, foldid, test = NULL) {
  f <- file.path(cache, sprintf("%s_%d_%s.rds", ds, nrow(configs), name))
  if (file.exists(f)) return(readRDS(f))
  force(foldid)
  g <- do.call(rbind, mclapply(seq_len(nrow(configs)), fit_one, train = train, foldid = foldid,
    test = test, mc.cores = cores))
  saveRDS(g, f)
  g
}

# --- Paper-style: the best inner CV C-index on all the data --------------------
# Legacy folds: set.seed(1), one unused draw, then cv.glmnet's own fold draw.
set.seed(1)
invisible(sample(1:10, size = n, replace = TRUE))
legacy_folds <- sample(rep(seq(10), length = n))
full <- run_grid("full", seq_len(n), legacy_folds)
stopifnot("published configuration does not reproduce the published C-index" =
  round(full[1, "inner"], 4) == pub$c)
message("Self-check passed: published configuration gives C = ", pub$c)

# --- Nested CV ----------------------------------------------------------------
set.seed(1)
strat_folds <- function(k, idx) {        # outer folds balanced for deaths
  f <- integer(length(idx))
  for (s in 0:1) { j <- which(y[idx, 2] == s); f[j] <- sample(rep(seq_len(k), length = length(j))) }
  f
}
outer <- list()
for (r in seq_len(n_repeats)) {
  of <- strat_folds(n_outer, seq_len(n))
  for (k in seq_len(n_outer)) {
    train <- which(of != k); test <- which(of == k)
    inner_folds <- sample(rep(seq(10), length = length(train)))
    g <- run_grid(sprintf("r%dk%d", r, k), train, inner_folds, test)
    best <- which.max(g[, "inner"])
    outer[[length(outer) + 1L]] <- data.frame(repeat_ = r, fold = k, test_deaths = sum(y[test, 2]),
      chosen = best, chosen_inner_c = g[best, "inner"], chosen_test_c = g[best, "test"],
      published_cfg_inner_c = g[1, "inner"], published_cfg_test_c = g[1, "test"],
      mean_cfg_test_c = mean(g[, "test"]))
    message(sprintf("repeat %d fold %d: inner %.3f, test %.3f", r, k, g[best, "inner"], g[best, "test"]))
  }
}
outer <- do.call(rbind, outer)

# --- Output -------------------------------------------------------------------
se <- function(v) sd(v) / sqrt(length(v))
summary <- data.frame(dataset = toupper(ds), patients = n, deaths = sum(y[, 2]),
  configs_searched = nrow(configs),
  published_c = pub$c,
  paper_style_best_c = max(full[, "inner"]),
  nested_selected_inner_c = mean(outer$chosen_inner_c),
  nested_test_c = mean(outer$chosen_test_c), nested_test_c_se = se(outer$chosen_test_c),
  published_cfg_test_c = mean(outer$published_cfg_test_c),
  any_cfg_mean_test_c = mean(outer$mean_cfg_test_c))
configs$full_data_inner_c <- full[, "inner"]
utils::write.csv(configs, file.path(out, paste0(ds, "_configs.csv")), row.names = FALSE)
utils::write.csv(outer, file.path(out, paste0(ds, "_outer_folds.csv")), row.names = FALSE)
utils::write.csv(summary, file.path(out, paste0(ds, "_summary.csv")), row.names = FALSE)
writeLines(utils::capture.output(utils::sessionInfo()), file.path(out, "sessionInfo.txt"))
print(t(summary), digits = 3)
