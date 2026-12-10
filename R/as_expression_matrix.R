#' Coerce expression input to a plain numeric matrix
#'
#' The scoring functions work on a genes-by-cells numeric matrix. This accepts
#' the Bioconductor containers that data usually arrives in — a
#' `SummarizedExperiment` or `SingleCellExperiment` — and extracts one assay as
#' that matrix. Plain matrices pass through untouched, so every function that
#' takes an expression matrix also takes these objects.
#'
#' @param x A numeric matrix, or a `SummarizedExperiment` /
#'   `SingleCellExperiment` (needs the \pkg{SummarizedExperiment} package).
#' @param assay Assay name or index to extract. Defaults to `"logcounts"` when
#'   present, otherwise the first assay.
#'
#' @return A numeric matrix with features as rows and cells/samples as columns.
#' @export
#'
#' @examples
#' mat <- matrix(rnorm(30), nrow = 3, dimnames = list(paste0("g", 1:3), NULL))
#' identical(as_expression_matrix(mat), mat)
as_expression_matrix <- function(x, assay = NULL) {
  if (!inherits(x, "SummarizedExperiment")) return(x)
  if (!requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    stop("Package 'SummarizedExperiment' is required for this input.")
  }
  if (is.null(assay)) {
    nms <- SummarizedExperiment::assayNames(x)
    assay <- if ("logcounts" %in% nms) "logcounts" else 1L
  }
  # shortcut: densifies sparse/delayed assays; subset the object first if it
  # does not fit in memory.
  as.matrix(SummarizedExperiment::assay(x, assay))
}
