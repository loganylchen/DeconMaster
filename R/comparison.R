#' @title Comparison Utilities
#' @description Functions for comparing and aggregating results from
#'   multiple deconvolution methods. Includes Spearman correlation
#'   between methods and weighted consensus estimation.

#' Compare deconvolution results across methods
#'
#' Computes a pairwise Spearman correlation matrix between deconvolution
#' methods based on their estimated cell type fractions. For methods with
#' different cell type sets, only shared cell types are compared.
#'
#' @param results_list List of \code{\link{DeconvolutionResult}} objects
#'   from different methods.
#' @return A symmetric correlation matrix with method names as row and
#'   column names. Values range from -1 to 1.
#' @export
compare_methods <- function(results_list) {
  if (length(results_list) < 2) {
    stop("Need at least 2 DeconvolutionResult objects to compare.")
  }

  n_methods <- length(results_list)
  method_names <- vapply(results_list, function(r) r$method, character(1))

  cor_matrix <- matrix(1, nrow = n_methods, ncol = n_methods)
  rownames(cor_matrix) <- method_names
  colnames(cor_matrix) <- method_names

  for (i in seq_len(n_methods - 1)) {
    for (j in (i + 1):n_methods) {
      fracs_i <- results_list[[i]]$fractions
      fracs_j <- results_list[[j]]$fractions

      # Find common samples
      common_samples <- intersect(rownames(fracs_i), rownames(fracs_j))
      # Find common cell types
      common_cells <- intersect(colnames(fracs_i), colnames(fracs_j))

      if (length(common_samples) > 0 && length(common_cells) > 0) {
        vec_i <- as.vector(fracs_i[common_samples, common_cells, drop = FALSE])
        vec_j <- as.vector(fracs_j[common_samples, common_cells, drop = FALSE])
        rho <- stats::cor(vec_i, vec_j, method = "spearman")
      } else {
        # No overlap: use all values as flat vectors
        vec_i <- as.vector(fracs_i)
        vec_j <- as.vector(fracs_j)
        min_len <- min(length(vec_i), length(vec_j))
        rho <- stats::cor(vec_i[seq_len(min_len)],
                          vec_j[seq_len(min_len)],
                          method = "spearman")
      }

      cor_matrix[i, j] <- rho
      cor_matrix[j, i] <- rho
    }
  }

  cor_matrix
}

#' Compute consensus fractions from multiple methods
#'
#' Computes a weighted average of cell type fractions across multiple
#' deconvolution methods. Only cell types present in all methods are
#' included unless methods produce different cell type sets, in which
#' case a union is used with zero-filling.
#'
#' @param results_list List of \code{\link{DeconvolutionResult}} objects.
#' @param weights Optional numeric vector of method weights. If NULL,
#'   equal weights are used. Must sum to 1 or will be normalized.
#' @return A numeric matrix of consensus fractions (samples x cell types),
#'   normalized so each row sums to 1.
#' @export
consensus_fractions <- function(results_list, weights = NULL) {
  n_methods <- length(results_list)

  if (is.null(weights)) {
    weights <- rep(1 / n_methods, n_methods)
  } else {
    weights <- weights / sum(weights)
  }

  # Get union of all cell types and common samples
  all_cells <- unique(unlist(lapply(results_list, function(r) {
    colnames(r$fractions)
  })))
  common_samples <- Reduce(intersect, lapply(results_list, function(r) {
    rownames(r$fractions)
  }))

  n_samples <- length(common_samples)
  n_cells <- length(all_cells)

  consensus <- matrix(0, nrow = n_samples, ncol = n_cells)
  rownames(consensus) <- common_samples
  colnames(consensus) <- all_cells

  for (k in seq_len(n_methods)) {
    fracs <- results_list[[k]]$fractions
    avail_cells <- intersect(all_cells, colnames(fracs))
    avail_samples <- intersect(common_samples, rownames(fracs))

    if (length(avail_cells) > 0 && length(avail_samples) > 0) {
      consensus[avail_samples, avail_cells] <-
        consensus[avail_samples, avail_cells] +
        weights[k] * fracs[avail_samples, avail_cells]
    }
  }

  # Normalize rows to sum to 1
  row_sums <- rowSums(consensus)
  for (j in seq_len(n_samples)) {
    if (row_sums[j] > 0) {
      consensus[j, ] <- consensus[j, ] / row_sums[j]
    }
  }

  consensus
}
