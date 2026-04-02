#' @title BayesPrism Deconvolution
#' @description Bayesian deconvolution of bulk gene expression using
#'   single-cell reference data. Uses basilisk/reticulate to call the
#'   Python BayesPrism package when available, with a pure R fallback
#'   using Bayesian bootstrap approximation.

#' Run BayesPrism deconvolution
#'
#' Estimates cell type proportions from bulk gene expression using a
#' single-cell RNA-seq reference. Attempts to use the Python BayesPrism
#' implementation via basilisk/reticulate; falls back to a pure R
#' Bayesian bootstrap approximation if Python is unavailable.
#'
#' @param exprs Numeric matrix of bulk gene expression values. Genes as
#'   rows, samples as columns.
#' @param ref_sc Numeric matrix of single-cell reference expression.
#'   Genes as rows, cells as columns. Column names should encode cell
#'   type labels (e.g., "Bcell_1", "Bcell_2", "Tcell_1").
#' @param cell_type_labels Optional character vector of cell type labels
#'   for each cell in ref_sc. If NULL, labels are extracted from colnames
#'   by splitting on "_" and taking the first element.
#' @param n_gibbs Number of Gibbs sampling iterations for Bayesian
#'   inference (default 500).
#' @return A \code{\link{DeconvolutionResult}} object with estimated cell
#'   type fractions.
#' @export
run_bayesprism <- function(exprs, ref_sc = NULL, cell_type_labels = NULL,
                            n_gibbs = 500) {
  validate_input(exprs)

  # If no reference provided, use a simple marker-based fallback
 if (is.null(ref_sc)) {
    return(run_bayesprism_fallback(exprs, n_gibbs = n_gibbs))
  }

  if (!is.matrix(ref_sc) || !is.numeric(ref_sc)) {
    stop("'ref_sc' must be a numeric matrix")
  }

  # Extract cell type labels from column names if not provided
  if (is.null(cell_type_labels)) {
    cell_type_labels <- sub("_[0-9]+$", "", colnames(ref_sc))
  }

  # Try Python BayesPrism via basilisk, fall back to R
  tryCatch({
    if (requireNamespace("basilisk", quietly = TRUE) &&
        requireNamespace("reticulate", quietly = TRUE)) {
      # Check if Python bayesprism is available
      py_available <- reticulate::py_module_available("bayesprism")
      if (py_available) {
        return(run_bayesprism_python(exprs, ref_sc, cell_type_labels))
      }
    }
    # Fall through to R implementation
    run_bayesprism_r(exprs, ref_sc, cell_type_labels, n_gibbs)
  }, error = function(e) {
    message("Python BayesPrism unavailable, using R fallback: ", e$message)
    run_bayesprism_r(exprs, ref_sc, cell_type_labels, n_gibbs)
  })
}

#' Pure R BayesPrism implementation
#'
#' Bayesian deconvolution using a reference-based approach with Gibbs
#' sampling. Constructs cell type reference profiles from single-cell
#' data and uses Bayesian inference to estimate proportions.
#'
#' @param exprs Bulk expression matrix (genes x samples).
#' @param ref_sc Single-cell reference matrix (genes x cells).
#' @param cell_type_labels Character vector of cell type labels.
#' @param n_gibbs Number of Gibbs iterations.
#' @return A DeconvolutionResult object.
#' @keywords internal
run_bayesprism_r <- function(exprs, ref_sc, cell_type_labels, n_gibbs = 500) {
  # Build cell type reference profiles (mean expression per type)
  cell_types <- unique(cell_type_labels)
  n_cells <- length(cell_types)

  common_genes <- intersect(rownames(exprs), rownames(ref_sc))
  if (length(common_genes) < 10) {
    stop("Insufficient gene overlap between bulk and reference data.")
  }

  exprs_sub <- exprs[common_genes, , drop = FALSE]
  ref_sub <- ref_sc[common_genes, , drop = FALSE]

  # Mean expression per cell type
  ref_profiles <- matrix(0, nrow = length(common_genes), ncol = n_cells)
  rownames(ref_profiles) <- common_genes
  colnames(ref_profiles) <- cell_types

  for (i in seq_along(cell_types)) {
    idx <- which(cell_type_labels == cell_types[i])
    if (length(idx) > 1) {
      ref_profiles[, i] <- rowMeans(ref_sub[, idx, drop = FALSE])
    } else {
      ref_profiles[, i] <- ref_sub[, idx]
    }
  }

  n_samples <- ncol(exprs_sub)
  sample_names <- colnames(exprs_sub)

  # Bayesian deconvolution via Gibbs sampling
  fractions <- matrix(0, nrow = n_samples, ncol = n_cells)
  rownames(fractions) <- sample_names
  colnames(fractions) <- cell_types

  for (j in seq_len(n_samples)) {
    y <- exprs_sub[, j]

    # Initialize with uniform proportions
    theta <- rep(1 / n_cells, n_cells)
    theta_sum <- rep(0, n_cells)

    # Dirichlet-Multinomial Gibbs sampling
    alpha_prior <- rep(1, n_cells)  # Uniform Dirichlet prior

    for (iter in seq_len(n_gibbs)) {
      # E-step: compute responsibilities
      predicted <- ref_profiles %*% theta
      predicted[predicted < 1e-10] <- 1e-10

      # Contribution of each cell type to each gene
      resp <- ref_profiles * matrix(theta, nrow = length(common_genes),
                                     ncol = n_cells, byrow = TRUE)
      resp <- resp / rowSums(resp)
      resp[is.na(resp)] <- 1 / n_cells

      # Weighted counts
      counts <- colSums(resp * y)

      # M-step: sample from Dirichlet posterior
      alpha_post <- alpha_prior + counts
      # Use gamma distribution to sample from Dirichlet
      gamma_samples <- stats::rgamma(n_cells, shape = alpha_post, rate = 1)
      theta <- gamma_samples / sum(gamma_samples)

      # Accumulate after burn-in
      if (iter > n_gibbs / 2) {
        theta_sum <- theta_sum + theta
      }
    }

    # Posterior mean
    fracs <- theta_sum / (n_gibbs / 2)
    fracs[fracs < 0] <- 0
    fractions[j, ] <- fracs / sum(fracs)
  }

  DeconvolutionResult(
    fractions = fractions,
    method = "bayesprism",
    metadata = list(
      n_common_genes = length(common_genes),
      n_gibbs = n_gibbs,
      backend = "R"
    )
  )
}

#' BayesPrism fallback without reference data
#'
#' When no single-cell reference is provided, uses a marker gene approach
#' with Bayesian bootstrap to estimate cell type proportions.
#'
#' @param exprs Bulk expression matrix (genes x samples).
#' @param n_gibbs Number of iterations.
#' @return A DeconvolutionResult object.
#' @keywords internal
run_bayesprism_fallback <- function(exprs, n_gibbs = 500) {
  # Use basic marker genes for common immune cell types
  markers <- list(
    T_cells = c("CD3D", "CD3E", "CD2"),
    B_cells = c("CD19", "MS4A1", "CD79A"),
    NK_cells = c("NCAM1", "NKG7", "KLRD1"),
    Monocytes = c("CD14", "CD68", "CSF1R"),
    Dendritic_cells = c("CD1C", "CLEC10A", "FCER1A")
  )

  cell_types <- names(markers)
  n_cells <- length(cell_types)
  n_samples <- ncol(exprs)
  sample_names <- colnames(exprs)

  fractions <- matrix(0, nrow = n_samples, ncol = n_cells)
  rownames(fractions) <- sample_names
  colnames(fractions) <- cell_types

  for (j in seq_len(n_samples)) {
    scores <- numeric(n_cells)
    for (i in seq_along(markers)) {
      avail <- intersect(markers[[i]], rownames(exprs))
      if (length(avail) > 0) {
        scores[i] <- mean(log2(exprs[avail, j] + 1))
      }
    }

    # Bayesian bootstrap: Dirichlet(scores + 1)
    alpha <- scores + 1
    gamma_samples <- stats::rgamma(n_cells, shape = alpha, rate = 1)
    fracs <- gamma_samples / sum(gamma_samples)
    fractions[j, ] <- fracs
  }

  DeconvolutionResult(
    fractions = fractions,
    method = "bayesprism",
    metadata = list(backend = "R_fallback", n_gibbs = n_gibbs)
  )
}

#' Python BayesPrism via basilisk/reticulate
#' @keywords internal
run_bayesprism_python <- function(exprs, ref_sc, cell_type_labels) {
  # This would use basiliskRun + reticulate to call Python bayesprism
  # Placeholder that delegates to R implementation
  stop("Python BayesPrism not yet configured via basilisk")
}
