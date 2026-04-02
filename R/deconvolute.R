#' @title Unified Deconvolution Entry Point
#' @description Main function for running immune cell deconvolution on
#'   bulk gene expression data. Provides a single interface to access
#'   all supported deconvolution methods.

#' Run immune cell deconvolution
#'
#' Unified entry point for running one or more deconvolution methods on
#' a gene expression matrix. Supports CIBERSORT, MCP-counter, xCell,
#' EPIC, quanTIseq, and BayesPrism.
#'
#' @param exprs Numeric matrix of gene expression values. Genes as
#'   rownames, samples as colnames.
#' @param methods Character vector of method names, or "all" to run
#'   all methods. Default is "all" (excludes bayesprism unless a
#'   reference is provided).
#' @param ... Additional arguments passed to individual methods (e.g.,
#'   \code{signature_matrix} for CIBERSORT, \code{ref_sc} for BayesPrism).
#' @return A named list of \code{\link{DeconvolutionResult}} objects,
#'   one per method.
#'
#' @examples
#' \dontrun{
#' # Create example expression matrix
#' exprs <- matrix(abs(rnorm(1000)), nrow = 100, ncol = 10)
#' rownames(exprs) <- paste0("Gene", 1:100)
#' colnames(exprs) <- paste0("Sample", 1:10)
#'
#' # Run all methods
#' results <- deconvolute(exprs)
#'
#' # Run specific methods
#' results <- deconvolute(exprs, methods = c("cibersort", "epic"))
#' }
#' @export
deconvolute <- function(exprs, methods = "all", ...) {
  validate_input(exprs)

  if (length(methods) == 1 && methods == "all") {
    methods <- NULL  # run_all default excludes bayesprism
  }

  run_all(exprs, methods = methods, ...)
}
