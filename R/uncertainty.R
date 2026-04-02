#' @title Bayesian Uncertainty Quantification
#' @description Computes consensus estimates with confidence intervals
#'   across multiple deconvolution methods using bootstrap resampling
#'   of method weights with a Dirichlet prior.

#' Compute consensus with uncertainty
#'
#' Combines results from multiple deconvolution methods into a consensus
#' estimate with 95% confidence intervals. Uses bootstrap resampling
#' of method weights drawn from a Dirichlet distribution to quantify
#' uncertainty in the consensus.
#'
#' @param results_list List of \code{\link{DeconvolutionResult}} objects
#'   from different methods. Must contain at least 2.
#' @param n_bootstrap Number of bootstrap iterations (default 1000).
#' @return A list with three matrices (samples x cell types):
#'   \describe{
#'     \item{point_estimate}{Consensus fractions (posterior mean).}
#'     \item{ci_lower}{Lower bound of 95% credible interval.}
#'     \item{ci_upper}{Upper bound of 95% credible interval.}
#'   }
#' @export
compute_consensus <- function(results_list, n_bootstrap = 1000) {
  if (length(results_list) < 2) {
    stop("Need at least 2 DeconvolutionResult objects for consensus.")
  }

  n_methods <- length(results_list)

  # Find common samples and union of cell types
  common_samples <- Reduce(intersect, lapply(results_list, function(r) {
    rownames(r$fractions)
  }))
  all_cells <- unique(unlist(lapply(results_list, function(r) {
    colnames(r$fractions)
  })))

  n_samples <- length(common_samples)
  n_cells <- length(all_cells)

  # Create aligned fractions arrays (methods x samples x cells)
  aligned <- array(0, dim = c(n_methods, n_samples, n_cells))
  for (k in seq_len(n_methods)) {
    fracs <- results_list[[k]]$fractions
    avail_cells <- intersect(all_cells, colnames(fracs))
    avail_samples <- intersect(common_samples, rownames(fracs))

    cell_idx <- match(avail_cells, all_cells)
    sample_idx <- match(avail_samples, common_samples)

    aligned[k, sample_idx, cell_idx] <- fracs[avail_samples, avail_cells]
  }

  # Bootstrap: resample method weights from Dirichlet(1, 1, ..., 1)
  # and compute weighted consensus
  boot_results <- array(0, dim = c(n_bootstrap, n_samples, n_cells))

  alpha_prior <- rep(1, n_methods)  # Uniform Dirichlet prior

  for (b in seq_len(n_bootstrap)) {
    # Sample weights from Dirichlet(alpha)
    gamma_draws <- stats::rgamma(n_methods, shape = alpha_prior, rate = 1)
    weights <- gamma_draws / sum(gamma_draws)

    # Weighted consensus
    for (j in seq_len(n_samples)) {
      weighted_sum <- rep(0, n_cells)
      for (k in seq_len(n_methods)) {
        weighted_sum <- weighted_sum + weights[k] * aligned[k, j, ]
      }
      # Normalize to sum to 1
      total <- sum(weighted_sum)
      if (total > 0) {
        weighted_sum <- weighted_sum / total
      }
      boot_results[b, j, ] <- weighted_sum
    }
  }

  # Compute point estimates and CIs
  point_estimate <- matrix(0, nrow = n_samples, ncol = n_cells)
  ci_lower <- matrix(0, nrow = n_samples, ncol = n_cells)
  ci_upper <- matrix(0, nrow = n_samples, ncol = n_cells)

  for (j in seq_len(n_samples)) {
    for (c in seq_len(n_cells)) {
      boot_vals <- boot_results[, j, c]
      point_estimate[j, c] <- mean(boot_vals)
      ci_lower[j, c] <- stats::quantile(boot_vals, 0.025)
      ci_upper[j, c] <- stats::quantile(boot_vals, 0.975)
    }
  }

  rownames(point_estimate) <- common_samples
  colnames(point_estimate) <- all_cells
  rownames(ci_lower) <- common_samples
  colnames(ci_lower) <- all_cells
  rownames(ci_upper) <- common_samples
  colnames(ci_upper) <- all_cells

  list(
    point_estimate = point_estimate,
    ci_lower = ci_lower,
    ci_upper = ci_upper
  )
}
