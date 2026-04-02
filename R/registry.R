#' @title Method Registry
#' @description Registry of available deconvolution methods. Provides
#'   functions to list, retrieve, and run deconvolution methods.

# Internal registry environment
.method_registry <- new.env(parent = emptyenv())
.method_registry$methods <- list(
  cibersort = list(fn = "run_cibersort", name = "CIBERSORT",
                    type = "proportion",
                    desc = "SVM-based deconvolution (22 cell types)"),
  mcpcounter = list(fn = "run_mcpcounter", name = "MCP-counter",
                     type = "score",
                     desc = "Marker gene scoring (8 cell types)"),
  xcell = list(fn = "run_xcell", name = "xCell",
                type = "score",
                desc = "ssGSEA enrichment scoring (14 cell types)"),
  epic = list(fn = "run_epic", name = "EPIC",
               type = "proportion",
               desc = "Constrained optimization (8 cell types)"),
  quantiseq = list(fn = "run_quantiseq", name = "quanTIseq",
                    type = "proportion",
                    desc = "NNLS deconvolution (10 cell types)"),
  bayesprism = list(fn = "run_bayesprism", name = "BayesPrism",
                     type = "proportion",
                     desc = "Bayesian deconvolution with SC reference")
)

#' List available deconvolution methods
#'
#' Returns a character vector of method identifiers that can be passed
#' to \code{\link{deconvolute}} or \code{\link{get_method}}.
#'
#' @return Character vector of method names.
#' @export
list_methods <- function() {
  names(.method_registry$methods)
}

#' Get a deconvolution method function
#'
#' Retrieves the function for a specific deconvolution method by name.
#'
#' @param name Character string identifying the method (e.g., "cibersort").
#' @return The deconvolution function.
#' @export
get_method <- function(name) {
  name <- tolower(name)
  if (!name %in% names(.method_registry$methods)) {
    stop("Unknown method: '", name, "'. Available methods: ",
         paste(list_methods(), collapse = ", "))
  }
  fn_name <- .method_registry$methods[[name]]$fn
  get(fn_name, envir = asNamespace("DeconMaster"))
}

#' Run multiple deconvolution methods
#'
#' Runs one or more deconvolution methods on a gene expression matrix.
#' By default runs all available methods.
#'
#' @param exprs Numeric matrix of gene expression values. Genes as rows,
#'   samples as columns.
#' @param methods Character vector of method names to run. NULL (default)
#'   runs all methods except bayesprism (which requires a reference).
#' @param parallel Logical; if TRUE and BiocParallel is available, runs
#'   methods in parallel.
#' @param ... Additional arguments passed to individual methods.
#' @return Named list of \code{\link{DeconvolutionResult}} objects.
#' @export
run_all <- function(exprs, methods = NULL, parallel = FALSE, ...) {
  validate_input(exprs)

  if (is.null(methods)) {
    # Default: all methods except bayesprism (needs SC reference)
    methods <- setdiff(list_methods(), "bayesprism")
  }

  run_one <- function(method_name) {
    fn <- get_method(method_name)
    tryCatch(
      fn(exprs, ...),
      error = function(e) {
        warning("Method '", method_name, "' failed: ", e$message)
        NULL
      }
    )
  }

  if (parallel && requireNamespace("BiocParallel", quietly = TRUE)) {
    results <- BiocParallel::bplapply(methods, run_one)
  } else {
    results <- lapply(methods, run_one)
  }

  names(results) <- methods
  # Remove NULL results from failed methods
  results[!vapply(results, is.null, logical(1))]
}
