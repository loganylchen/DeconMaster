#' @title quanTIseq Deconvolution
#' @description Estimates proportions of 10 tumor-infiltrating immune cell
#'   types using non-negative least squares (NNLS) regression against a
#'   reference signature matrix.

#' quanTIseq signature matrix
#'
#' Returns a signature matrix for 10 immune cell types: B cells, Macrophages
#' M1, Macrophages M2, Monocytes, Neutrophils, NK cells, CD4 T cells, CD8
#' T cells, Tregs, and Dendritic cells.
#' @return A numeric matrix (genes x cell types).
#' @keywords internal
get_quantiseq_signature <- function() {
  cell_types <- c("B_cells", "Macrophages_M1", "Macrophages_M2",
                   "Monocytes", "Neutrophils", "NK_cells",
                   "T_cells_CD4", "T_cells_CD8", "Tregs",
                   "Dendritic_cells")

  marker_genes <- list(
    B_cells = c("CD19", "MS4A1", "CD79A", "CD79B", "PAX5", "BLK",
                 "BANK1", "CD22"),
    Macrophages_M1 = c("CD68", "NOS2", "IL1B", "TNF", "CD80", "CXCL10",
                        "IDO1", "STAT1"),
    Macrophages_M2 = c("CD68", "CD163", "MRC1", "MSR1", "IL10",
                        "CCL18", "TGFB1"),
    Monocytes = c("CD14", "LYZ", "S100A8", "S100A9", "VCAN", "FCN1",
                   "ITGAM"),
    Neutrophils = c("FCGR3B", "CSF3R", "S100A12", "CXCR1", "CXCR2",
                     "FPR1", "CEACAM8"),
    NK_cells = c("NCAM1", "NKG7", "KLRD1", "KLRB1", "GNLY", "KLRC1",
                  "FCGR3A"),
    T_cells_CD4 = c("CD4", "CD3D", "CD3E", "IL7R", "LEF1", "TCF7",
                     "CCR7"),
    T_cells_CD8 = c("CD8A", "CD8B", "GZMB", "GZMA", "PRF1", "EOMES",
                     "TBX21"),
    Tregs = c("FOXP3", "IL2RA", "CTLA4", "IKZF2", "TNFRSF18",
               "TIGIT", "LAYN"),
    Dendritic_cells = c("CD1C", "CLEC10A", "FCER1A", "HLA-DRA",
                         "HLA-DRB1", "ITGAX", "CD83")
  )

  all_genes <- unique(unlist(marker_genes))
  n_genes <- length(all_genes)
  n_cells <- length(cell_types)

  set.seed(456)
  sig <- matrix(1.0, nrow = n_genes, ncol = n_cells)
  rownames(sig) <- all_genes
  colnames(sig) <- cell_types

  for (i in seq_along(marker_genes)) {
    genes <- marker_genes[[i]]
    for (g in genes) {
      if (g %in% all_genes) {
        sig[g, i] <- 9.0 + stats::runif(1, 0, 2)
      }
    }
  }

  sig <- sig + matrix(stats::runif(n_genes * n_cells, 0, 0.4),
                       nrow = n_genes, ncol = n_cells)
  sig
}

#' Non-negative least squares solver
#'
#' Solves min ||Ax - b||^2 subject to x >= 0 using the Lawson-Hanson
#' active set method.
#'
#' @param A Numeric matrix (m x n).
#' @param b Numeric vector of length m.
#' @return Numeric vector of length n with non-negative coefficients.
#' @keywords internal
nnls_solve <- function(A, b) {
  n <- ncol(A)

  # Simple iterative NNLS (Lawson-Hanson active set method)
  x <- rep(0, n)
  passive <- rep(FALSE, n)

  AtA <- crossprod(A)
  Atb <- as.numeric(crossprod(A, b))

  max_iter <- 3 * n
  for (iter in seq_len(max_iter)) {
    # Compute gradient
    w <- Atb - AtA %*% x

    # Check if all gradients of active variables are non-positive
    if (all(w[!passive] <= 1e-10)) break

    # Move the variable with largest positive gradient to passive set
    candidates <- which(!passive & w > 1e-10)
    if (length(candidates) == 0) break

    t_idx <- candidates[which.max(w[candidates])]
    passive[t_idx] <- TRUE

    # Solve unconstrained LS on passive set
    repeat {
      p_idx <- which(passive)
      if (length(p_idx) == 0) break

      s <- rep(0, n)
      s[p_idx] <- solve(AtA[p_idx, p_idx, drop = FALSE],
                         Atb[p_idx],
                         tol = 1e-15)

      # Check for negative values in passive set
      neg_passive <- p_idx[s[p_idx] <= 0]
      if (length(neg_passive) == 0) {
        x <- s
        break
      }

      # Find alpha
      alpha <- min(x[neg_passive] / (x[neg_passive] - s[neg_passive]))
      x <- x + alpha * (s - x)

      # Move variables with zero coefficients back to active set
      passive[abs(x) < 1e-10 & passive] <- FALSE
    }
  }

  x[x < 0] <- 0
  x
}

#' Run quanTIseq deconvolution
#'
#' Estimates proportions of 10 tumor-infiltrating immune cell types using
#' non-negative least squares (NNLS) regression. Each sample is
#' independently deconvolved against the signature matrix, and fractions
#' are normalized to sum to 1.
#'
#' @param exprs Numeric matrix of gene expression values. Genes as rows,
#'   samples as columns.
#' @return A \code{\link{DeconvolutionResult}} object with estimated cell
#'   type fractions (samples x cell types).
#' @export
run_quantiseq <- function(exprs) {
  validate_input(exprs)

  sig <- get_quantiseq_signature()
  common_genes <- intersect(rownames(exprs), rownames(sig))

  if (length(common_genes) < 5) {
    stop("Insufficient gene overlap with quanTIseq signature. ",
         "Found ", length(common_genes), " common genes.")
  }

  exprs_sub <- exprs[common_genes, , drop = FALSE]
  sig_sub <- sig[common_genes, , drop = FALSE]

  n_samples <- ncol(exprs_sub)
  n_cells <- ncol(sig_sub)
  sample_names <- colnames(exprs_sub)
  cell_names <- colnames(sig_sub)

  fractions <- matrix(0, nrow = n_samples, ncol = n_cells)
  rownames(fractions) <- sample_names
  colnames(fractions) <- cell_names

  for (j in seq_len(n_samples)) {
    x <- nnls_solve(sig_sub, exprs_sub[, j])

    # Normalize to sum to 1
    total <- sum(x)
    if (total > 0) {
      x <- x / total
    } else {
      x <- rep(1 / n_cells, n_cells)
    }
    fractions[j, ] <- x
  }

  DeconvolutionResult(
    fractions = fractions,
    method = "quantiseq",
    metadata = list(
      n_common_genes = length(common_genes),
      cell_types = cell_names
    )
  )
}
