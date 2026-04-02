#' @title DeconMaster Core Classes and Validation
#' @description Core S3 classes, constructors, and input validation for
#'   immune cell deconvolution from bulk gene expression data.

#' Create a DeconvolutionResult object
#'
#' Constructs an S3 object holding cell type fraction estimates from a
#' deconvolution method. The fractions matrix has samples as rows and
#' cell types as columns.
#'
#' @param fractions Numeric matrix with samples as rows and cell types as
#'   columns. Row names are sample identifiers; column names are cell type
#'   names.
#' @param method Character string naming the deconvolution method (e.g.,
#'   "cibersort", "epic").
#' @param metadata Optional named list of method-specific metadata (e.g.,
#'   p-values, RMSE, correlation).
#' @return An S3 object of class \code{DeconvolutionResult}.
#' @export
DeconvolutionResult <- function(fractions, method, metadata = list()) {
  if (!is.matrix(fractions) || !is.numeric(fractions)) {
    stop("'fractions' must be a numeric matrix")
  }
  if (!is.character(method) || length(method) != 1) {
    stop("'method' must be a single character string")
  }
  if (nchar(method) == 0) {
    stop("'method' must be a non-empty string")
  }

  structure(
    list(
      fractions = fractions,
      method = method,
      metadata = metadata
    ),
    class = "DeconvolutionResult"
  )
}

#' Print a DeconvolutionResult
#'
#' @param x A DeconvolutionResult object.
#' @param ... Additional arguments (ignored).
#' @export
print.DeconvolutionResult <- function(x, ...) {
  cat("DeconvolutionResult\n")
  cat("  Method:", x$method, "\n")
  cat("  Samples:", nrow(x$fractions), "\n")
  cat("  Cell types:", ncol(x$fractions), "\n")
  if (length(x$metadata) > 0) {
    cat("  Metadata:", paste(names(x$metadata), collapse = ", "), "\n")
  }
  invisible(x)
}

#' Summarize a DeconvolutionResult
#'
#' @param object A DeconvolutionResult object.
#' @param ... Additional arguments (ignored).
#' @return A list with method name, sample count, cell type count, and
#'   per-cell-type mean fractions.
#' @export
summary.DeconvolutionResult <- function(object, ...) {
  means <- colMeans(object$fractions)
  list(
    method = object$method,
    n_samples = nrow(object$fractions),
    n_celltypes = ncol(object$fractions),
    mean_fractions = means,
    metadata = object$metadata
  )
}

#' Validate a gene expression matrix
#'
#' Checks that the input is a numeric matrix with gene names as rownames
#' and sample names as colnames. Values must be non-negative and contain
#' no missing values. At least 10 genes are required.
#'
#' @param exprs A numeric matrix of gene expression values. Genes as rows,
#'   samples as columns.
#' @return TRUE invisibly if validation passes.
#' @export
validate_input <- function(exprs) {
  if (!is.matrix(exprs) || !is.numeric(exprs)) {
    stop("Input must be a numeric matrix")
  }
  if (is.null(rownames(exprs))) {
    stop("Expression matrix must have rownames (gene names)")
  }
  if (is.null(colnames(exprs))) {
    stop("Expression matrix must have colnames (sample names)")
  }
  if (any(is.na(exprs))) {
    stop("Expression matrix must not contain NA or missing values")
  }
  if (any(exprs < 0)) {
    stop("Expression matrix must not contain negative values")
  }
  if (nrow(exprs) < 10) {
    stop("Expression matrix must have at least 10 genes")
  }
  invisible(TRUE)
}
