test_that("matrices pass through unchanged", {
  m <- matrix(1:6 + 0, 2, dimnames = list(c("a", "b"), NULL))
  expect_identical(as_expression_matrix(m), m)
})

test_that("SummarizedExperiment / SingleCellExperiment inputs are scored like matrices", {
  skip_if_not_installed("SummarizedExperiment")
  set.seed(1)
  m <- matrix(rnorm(200), 20, dimnames = list(paste0("g", 1:20), paste0("c", 1:10)))
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(counts = abs(m), logcounts = m))

  expect_identical(as_expression_matrix(se), m)                 # prefers logcounts
  expect_identical(as_expression_matrix(se, "counts"), abs(m))
  expect_equal(calculate_mad(se), calculate_mad(m))
  expect_equal(score_gene_set(c("g1", "g5"), se), score_gene_set(c("g1", "g5"), m))
  expect_equal(
    score_multiomics(c("g1", "g5"), list(omics_block("rna", se, "mad"))),
    score_multiomics(c("g1", "g5"), list(omics_block("rna", m, "mad"))))

  skip_if_not_installed("SingleCellExperiment")
  sce <- SingleCellExperiment::SingleCellExperiment(assays = list(logcounts = m))
  expect_equal(calculate_mad(sce), calculate_mad(m))
})
