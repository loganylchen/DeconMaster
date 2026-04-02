#' @title xCell Deconvolution
#' @description Cell type enrichment scoring using a rank-based ssGSEA-like
#'   approach. Estimates abundance of 14 immune and stromal cell types from
#'   bulk gene expression using gene signature enrichment.

#' xCell gene signatures
#'
#' Returns a named list of gene signatures for 14 cell types used in
#' the xCell-style enrichment analysis. Each signature contains genes
#' specifically expressed in that cell type.
#' @return Named list of character vectors (gene symbols).
#' @keywords internal
get_xcell_signatures <- function() {
  list(
    CD4_T_cells = c("CD4", "CD3D", "CD3E", "IL7R", "LEF1", "TCF7",
                     "CD28", "LCK", "TRAT1"),
    CD8_T_cells = c("CD8A", "CD8B", "GZMB", "GZMA", "PRF1", "EOMES",
                     "TBX21", "RUNX3"),
    B_cells = c("CD19", "MS4A1", "CD79A", "CD79B", "PAX5", "BLK",
                 "BANK1", "CD22"),
    NK_cells = c("NCAM1", "NKG7", "KLRD1", "KLRB1", "GNLY", "KLRC1",
                  "KIR2DL3", "FCGR3A"),
    Monocytes = c("CD14", "LYZ", "S100A8", "S100A9", "VCAN", "FCN1",
                   "CD163", "CSF1R"),
    Macrophages = c("CD68", "CSF1R", "CD163", "MSR1", "MARCO", "MRC1",
                     "SIGLEC1", "CD14"),
    Dendritic_cells = c("CD1C", "CLEC10A", "FCER1A", "HLA-DRA",
                         "HLA-DRB1", "ITGAX", "CD83"),
    Tregs = c("FOXP3", "IL2RA", "CTLA4", "IKZF2", "TNFRSF18",
               "TIGIT", "LAYN"),
    Plasma_cells = c("CD38", "SDC1", "XBP1", "IRF4", "PRDM1",
                      "MZB1", "TNFRSF17"),
    Mast_cells = c("TPSAB1", "CPA3", "KIT", "HDC", "MS4A2",
                    "FCER1A", "GATA2"),
    Endothelial = c("PECAM1", "VWF", "CDH5", "ENG", "FLT1", "KDR",
                     "EMCN"),
    Fibroblasts = c("FAP", "PDGFRB", "ACTA2", "COL1A1", "COL1A2",
                     "DCN", "THY1"),
    Epithelial = c("EPCAM", "KRT18", "KRT19", "KRT8", "CDH1",
                    "MUC1", "CLDN4"),
    Neutrophils = c("FCGR3B", "CSF3R", "S100A12", "CXCR1", "CXCR2",
                     "FPR1", "CEACAM8")
  )
}

#' Compute ssGSEA-like enrichment score
#'
#' Implements a simplified single-sample Gene Set Enrichment Analysis
#' (ssGSEA) scoring procedure. Genes are ranked by expression, and
#' the enrichment score measures whether signature genes are
#' concentrated at the top of the ranked list.
#'
#' @param ranked_expr Named numeric vector of ranked gene expression
#'   (gene names as names, ranks as values).
#' @param signature Character vector of gene names in the signature.
#' @return Numeric enrichment score (non-negative).
#' @keywords internal
ssgsea_score <- function(ranked_expr, signature) {
  n <- length(ranked_expr)
  sig_genes <- intersect(signature, names(ranked_expr))

  if (length(sig_genes) == 0) return(0)

  # Get ranks of signature genes
  sig_ranks <- ranked_expr[sig_genes]

  # Enrichment score: normalized sum of ranks
  # Higher score = signature genes have higher expression
  n_hit <- length(sig_genes)
  n_miss <- n - n_hit

  if (n_hit == 0 || n_miss == 0) return(0)

  # Weighted running sum statistic (simplified ssGSEA)
  ranks_sorted <- sort(sig_ranks, decreasing = TRUE)
  score <- sum(ranks_sorted) / n_hit - (n + 1) / 2

  # Normalize to non-negative
  max(score, 0)
}

#' Run xCell deconvolution
#'
#' Estimates cell type abundances from bulk gene expression using
#' rank-based ssGSEA-like enrichment scoring for 14 cell type
#' signatures. Scores are normalized across cell types per sample.
#'
#' @param exprs Numeric matrix of gene expression values. Genes as rows,
#'   samples as columns.
#' @return A \code{\link{DeconvolutionResult}} object with enrichment
#'   scores (samples x cell types).
#' @export
run_xcell <- function(exprs) {
  validate_input(exprs)

  signatures <- get_xcell_signatures()
  n_samples <- ncol(exprs)
  n_cells <- length(signatures)
  cell_names <- names(signatures)
  sample_names <- colnames(exprs)

  scores <- matrix(0, nrow = n_samples, ncol = n_cells)
  rownames(scores) <- sample_names
  colnames(scores) <- cell_names

  for (j in seq_len(n_samples)) {
    # Rank genes by expression within each sample
    expr_vals <- exprs[, j]
    ranked <- rank(expr_vals, ties.method = "average")
    names(ranked) <- rownames(exprs)

    for (i in seq_along(signatures)) {
      scores[j, i] <- ssgsea_score(ranked, signatures[[i]])
    }
  }

  # Normalize: divide by max score per sample to get relative enrichment
  for (j in seq_len(n_samples)) {
    max_score <- max(scores[j, ])
    if (max_score > 0) {
      scores[j, ] <- scores[j, ] / max_score
    }
  }

  # Ensure non-negative
  scores[scores < 0] <- 0

  DeconvolutionResult(
    fractions = scores,
    method = "xcell",
    metadata = list(
      signature_overlap = sapply(signatures, function(s) {
        length(intersect(s, rownames(exprs)))
      })
    )
  )
}
