#' @title MCP-counter Deconvolution
#' @description Estimates immune and stromal cell populations using the
#'   Microenvironment Cell Populations (MCP) counter approach. Uses
#'   marker gene sets for 8 cell types and computes enrichment scores
#'   based on mean log2-transformed expression with quantile normalization.

#' MCP-counter marker gene sets
#'
#' Returns a named list of marker gene sets for 8 immune/stromal cell
#' populations. These gene sets are derived from the MCP-counter methodology:
#' T cells, CD8 T cells, Cytotoxic lymphocytes, NK cells, B lineage,
#' Monocytic lineage, Myeloid dendritic cells, and Neutrophils.
#' @return Named list of character vectors (gene symbols).
#' @keywords internal
get_mcp_markers <- function() {
  list(
    T_cells = c("CD3D", "CD3E", "CD2", "CD6", "SH2D1A", "TRAT1",
                 "CD28", "LCK"),
    CD8_T_cells = c("CD8A", "CD8B", "GZMB", "GZMA", "PRF1", "EOMES"),
    Cytotoxic_lymphocytes = c("GZMB", "NKG7", "GNLY", "PRF1", "GZMH",
                               "KLRK1"),
    NK_cells = c("NCAM1", "NKG7", "KLRD1", "KLRB1", "KLRC1", "KIR2DL3"),
    B_lineage = c("CD19", "MS4A1", "CD79A", "CD79B", "BLK", "BANK1",
                   "PAX5"),
    Monocytic_lineage = c("CD14", "CD68", "CSF1R", "LYZ", "S100A8",
                           "S100A9"),
    Myeloid_dendritic_cells = c("CD1C", "CLEC10A", "FCER1A", "HLA-DRA",
                                 "HLA-DRB1", "ITGAX"),
    Neutrophils = c("FCGR3B", "CSF3R", "S100A12", "CXCR1", "CXCR2",
                     "FPR1")
  )
}

#' Run MCP-counter deconvolution
#'
#' Computes abundance scores for 8 immune/stromal cell types from bulk
#' gene expression data. For each cell type, scores are the mean of
#' log2(expression + 1) values across the cell type's marker genes,
#' followed by quantile normalization across cell types per sample.
#'
#' @param exprs Numeric matrix of gene expression values. Genes as rows,
#'   samples as columns.
#' @return A \code{\link{DeconvolutionResult}} object with abundance
#'   scores (samples x cell types). Note: MCP-counter produces arbitrary
#'   scores, not proportions that sum to 1.
#' @export
run_mcpcounter <- function(exprs) {
  validate_input(exprs)

  markers <- get_mcp_markers()
  n_samples <- ncol(exprs)
  n_cells <- length(markers)
  cell_names <- names(markers)
  sample_names <- colnames(exprs)

  # Log2 transform
  log_exprs <- log2(exprs + 1)

  # Compute scores: mean of log2(expr+1) for available markers

  scores <- matrix(0, nrow = n_samples, ncol = n_cells)
  rownames(scores) <- sample_names
  colnames(scores) <- cell_names

  for (i in seq_along(markers)) {
    avail_genes <- intersect(markers[[i]], rownames(log_exprs))
    if (length(avail_genes) > 0) {
      subset_expr <- log_exprs[avail_genes, , drop = FALSE]
      scores[, i] <- colMeans(subset_expr)
    }
  }

  # Quantile normalization across cell types per sample
  # Rank-based normalization to [0, max] range
  for (j in seq_len(n_samples)) {
    vals <- scores[j, ]
    if (max(vals) > min(vals)) {
      ranks <- rank(vals, ties.method = "average")
      scores[j, ] <- (ranks - 1) / (n_cells - 1) * max(vals)
    }
  }

  # Ensure non-negative
  scores[scores < 0] <- 0

  DeconvolutionResult(
    fractions = scores,
    method = "mcpcounter",
    metadata = list(
      marker_overlap = sapply(markers, function(m) {
        length(intersect(m, rownames(exprs)))
      })
    )
  )
}
