#' @title Visualization Functions
#' @description Plotting functions for visualizing deconvolution results,
#'   method comparisons, and consensus estimates with confidence intervals.

#' Heatmap of cell type fractions
#'
#' Displays a heatmap of estimated cell type fractions across samples
#' from one or more deconvolution methods. Uses pheatmap for rendering.
#'
#' @param results_list List of \code{\link{DeconvolutionResult}} objects,
#'   or a single DeconvolutionResult.
#' @return The pheatmap object (invisibly).
#' @export
plot_heatmap <- function(results_list) {
  if (inherits(results_list, "DeconvolutionResult")) {
    results_list <- list(results_list)
  }

  # Combine all results into one matrix with method prefix
  combined <- NULL
  for (r in results_list) {
    fracs <- r$fractions
    colnames(fracs) <- paste0(r$method, ":", colnames(fracs))
    if (is.null(combined)) {
      combined <- fracs
    } else {
      # Align by sample names
      common <- intersect(rownames(combined), rownames(fracs))
      combined <- cbind(combined[common, , drop = FALSE],
                        fracs[common, , drop = FALSE])
    }
  }

  pheatmap::pheatmap(
    combined,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    scale = "none",
    color = grDevices::colorRampPalette(c("white", "steelblue", "darkblue"))(100),
    main = "Cell Type Fractions",
    fontsize_row = 8,
    fontsize_col = 7
  )
}

#' Correlation heatmap between methods
#'
#' Displays a heatmap of pairwise Spearman correlations between
#' deconvolution methods, as computed by \code{\link{compare_methods}}.
#'
#' @param comparison Correlation matrix from \code{\link{compare_methods}}.
#' @return A ggplot2 object.
#' @export
plot_correlation <- function(comparison) {
  # Convert to long format for ggplot
  methods <- rownames(comparison)
  n <- length(methods)

  df <- expand.grid(Method1 = methods, Method2 = methods,
                     stringsAsFactors = FALSE)
  df$Correlation <- as.vector(comparison)

  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$Method1, y = .data$Method2,
                                          fill = .data$Correlation)) +
    ggplot2::geom_tile(color = "white") +
    ggplot2::scale_fill_gradient2(low = "red", mid = "white", high = "blue",
                                   midpoint = 0, limits = c(-1, 1)) +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = "Method Correlation (Spearman)",
                  x = "", y = "", fill = "Rho") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))

  p
}

#' Plot consensus estimates with confidence intervals
#'
#' Displays point estimates and 95% credible intervals from
#' \code{\link{compute_consensus}} as a bar chart with error bars.
#'
#' @param consensus List with point_estimate, ci_lower, ci_upper matrices
#'   as returned by \code{\link{compute_consensus}}.
#' @param sample Character string specifying which sample to plot. If
#'   NULL, plots the first sample.
#' @return A ggplot2 object.
#' @export
plot_consensus <- function(consensus, sample = NULL) {
  if (is.null(sample)) {
    sample <- rownames(consensus$point_estimate)[1]
  }

  cell_types <- colnames(consensus$point_estimate)
  estimates <- consensus$point_estimate[sample, ]
  lower <- consensus$ci_lower[sample, ]
  upper <- consensus$ci_upper[sample, ]

  df <- data.frame(
    CellType = cell_types,
    Estimate = estimates,
    Lower = lower,
    Upper = upper,
    stringsAsFactors = FALSE
  )

  p <- ggplot2::ggplot(df, ggplot2::aes(x = stats::reorder(.data$CellType,
                                                              .data$Estimate),
                                          y = .data$Estimate)) +
    ggplot2::geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$Lower, ymax = .data$Upper),
                            width = 0.3) +
    ggplot2::coord_flip() +
    ggplot2::theme_minimal() +
    ggplot2::labs(title = paste("Consensus Fractions:", sample),
                  x = "Cell Type", y = "Fraction (95% CI)")

  p
}
