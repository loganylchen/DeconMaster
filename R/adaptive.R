#' @title AI Adaptive Method Selection
#' @description Uses random forest to recommend the best deconvolution
#'   methods based on data characteristics. Extracts features from the
#'   gene expression matrix and predicts which methods will perform
#'   best for the given dataset.

#' Extract data features for adaptive selection
#'
#' Computes a set of summary statistics from a gene expression matrix
#' that characterize the dataset. These features are used by the
#' adaptive method selector to recommend optimal methods.
#'
#' @param exprs Numeric matrix of gene expression values. Genes as rows,
#'   samples as columns.
#' @return Named numeric vector of dataset features including: n_genes,
#'   n_samples, mean_expr, sd_expr, sparsity, dynamic_range,
#'   coefficient_of_variation, skewness, and gene_correlation.
#' @export
extract_features <- function(exprs) {
  n_genes <- nrow(exprs)
  n_samples <- ncol(exprs)
  mean_expr <- mean(exprs)
  sd_expr <- stats::sd(as.vector(exprs))

  # Sparsity: fraction of near-zero values
  sparsity <- sum(exprs < 0.1) / length(exprs)

  # Dynamic range: log2(max/min of non-zero)
  nonzero <- exprs[exprs > 0]
  if (length(nonzero) > 1) {
    dynamic_range <- log2(max(nonzero) / min(nonzero))
  } else {
    dynamic_range <- 0
  }

  # Coefficient of variation across genes
  gene_means <- rowMeans(exprs)
  gene_sds <- apply(exprs, 1, stats::sd)
  cv_vals <- gene_sds / (gene_means + 1e-10)
  cv_mean <- mean(cv_vals, na.rm = TRUE)

  # Skewness (simplified)
  vals <- as.vector(exprs)
  m3 <- mean((vals - mean(vals))^3)
  skew <- m3 / (stats::sd(vals)^3 + 1e-10)

  # Mean pairwise gene correlation (subsample for speed)
  n_sub <- min(50, n_genes)
  sub_idx <- sample(n_genes, n_sub)
  if (n_samples >= 3) {
    gene_cor <- mean(abs(stats::cor(t(exprs[sub_idx, ]))), na.rm = TRUE)
  } else {
    gene_cor <- 0
  }

  c(
    n_genes = n_genes,
    n_samples = n_samples,
    mean_expr = mean_expr,
    sd_expr = sd_expr,
    sparsity = sparsity,
    dynamic_range = dynamic_range,
    coefficient_of_variation = cv_mean,
    skewness = skew,
    gene_correlation = gene_cor
  )
}

#' Build synthetic training data for method recommendation
#'
#' Creates a training dataset by generating synthetic gene expression
#' matrices with varying properties and scoring each method's suitability
#' based on heuristic rules derived from benchmarking studies.
#'
#' @param n_train Number of synthetic training examples.
#' @return A list with 'features' (data.frame) and 'labels' (factor).
#' @keywords internal
build_training_data <- function(n_train = 200) {
  set.seed(42)
  available_methods <- c("cibersort", "mcpcounter", "xcell", "epic", "quantiseq")

  features_list <- vector("list", n_train)
  labels <- character(n_train)

  for (i in seq_len(n_train)) {
    # Generate random data characteristics
    n_genes <- sample(100:20000, 1)
    n_samples <- sample(3:200, 1)
    mean_expr <- stats::runif(1, 1, 15)
    sd_expr <- stats::runif(1, 0.5, 10)
    sparsity <- stats::runif(1, 0, 0.8)
    dynamic_range <- stats::runif(1, 2, 20)
    cv <- stats::runif(1, 0.1, 3)
    skew <- stats::runif(1, -1, 5)
    gene_cor <- stats::runif(1, 0, 0.8)

    features_list[[i]] <- c(
      n_genes = n_genes,
      n_samples = n_samples,
      mean_expr = mean_expr,
      sd_expr = sd_expr,
      sparsity = sparsity,
      dynamic_range = dynamic_range,
      coefficient_of_variation = cv,
      skewness = skew,
      gene_correlation = gene_cor
    )

    # Heuristic scoring rules based on published benchmarks:
    scores <- numeric(length(available_methods))
    names(scores) <- available_methods

    # CIBERSORT: best with many genes, moderate samples
    scores["cibersort"] <- ifelse(n_genes > 5000, 2, 0) +
      ifelse(n_samples >= 5, 1, 0) + ifelse(sparsity < 0.3, 1, 0)

    # MCP-counter: robust, works with fewer genes
    scores["mcpcounter"] <- 1 + ifelse(n_genes < 5000, 1, 0) +
      ifelse(sparsity > 0.3, 1, 0)

    # xCell: best with many genes, handles heterogeneity
    scores["xcell"] <- ifelse(n_genes > 3000, 2, 0) +
      ifelse(cv > 1, 1, 0) + ifelse(gene_cor > 0.3, 1, 0)

    # EPIC: good with clean data, moderate gene count
    scores["epic"] <- ifelse(sparsity < 0.2, 2, 0) +
      ifelse(dynamic_range > 5, 1, 0) + ifelse(n_samples >= 3, 1, 0)

    # quanTIseq: robust across conditions
    scores["quantiseq"] <- 1 + ifelse(n_samples >= 5, 1, 0) +
      ifelse(mean_expr > 5, 1, 0)

    # Best method for this configuration
    labels[i] <- names(which.max(scores + stats::runif(5, 0, 0.5)))
  }

  features_df <- as.data.frame(do.call(rbind, features_list))
  list(features = features_df, labels = factor(labels))
}

#' Recommend deconvolution methods
#'
#' Uses a random forest classifier trained on synthetic benchmark data
#' to recommend the most suitable deconvolution methods for a given
#' gene expression dataset.
#'
#' @param exprs Numeric matrix of gene expression values. Genes as rows,
#'   samples as columns.
#' @param top_k Integer; number of methods to recommend (default 3).
#' @return Character vector of recommended method names, ordered by
#'   predicted suitability.
#' @export
recommend_methods <- function(exprs, top_k = 3) {
  features <- extract_features(exprs)

  # Build training data and train random forest
  training <- build_training_data()

  rf_model <- randomForest::randomForest(
    x = training$features,
    y = training$labels,
    ntree = 100,
    importance = FALSE
  )

  # Predict class probabilities for this dataset
  new_data <- as.data.frame(t(features))
  probs <- predict(rf_model, new_data, type = "prob")

  # Sort by probability and return top_k
  sorted_methods <- names(sort(probs[1, ], decreasing = TRUE))
  utils::head(sorted_methods, top_k)
}
