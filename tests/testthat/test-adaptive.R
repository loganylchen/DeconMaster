# Tests for AI adaptive method selection

# Helper: create test expression matrix
make_adaptive_exprs <- function(ngenes = 200, nsamples = 10) {
  mat <- matrix(abs(rnorm(ngenes * nsamples, mean = 10, sd = 5)),
                nrow = ngenes, ncol = nsamples)
  rownames(mat) <- paste0("Gene", seq_len(ngenes))
  colnames(mat) <- paste0("Sample", seq_len(nsamples))
  mat
}

# --- extract_features ---

test_that("extract_features returns a named numeric vector", {
  exprs <- make_adaptive_exprs()
  features <- extract_features(exprs)
  expect_type(features, "double")
  expect_false(is.null(names(features)))
})

test_that("extract_features includes expected feature names", {
  exprs <- make_adaptive_exprs()
  features <- extract_features(exprs)
  expected_features <- c("n_genes", "n_samples", "mean_expr", "sd_expr",
                          "sparsity", "dynamic_range")
  for (feat in expected_features) {
    expect_true(feat %in% names(features),
                info = paste("Missing feature:", feat))
  }
})

test_that("extract_features values are finite", {
  exprs <- make_adaptive_exprs()
  features <- extract_features(exprs)
  expect_true(all(is.finite(features)))
})

test_that("extract_features n_genes matches input", {
  exprs <- make_adaptive_exprs(ngenes = 150)
  features <- extract_features(exprs)
  expect_equal(features[["n_genes"]], 150)
})

test_that("extract_features n_samples matches input", {
  exprs <- make_adaptive_exprs(nsamples = 8)
  features <- extract_features(exprs)
  expect_equal(features[["n_samples"]], 8)
})

test_that("extract_features sparsity is between 0 and 1", {
  exprs <- make_adaptive_exprs()
  features <- extract_features(exprs)
  expect_true(features[["sparsity"]] >= 0 && features[["sparsity"]] <= 1)
})

# --- recommend_methods ---

test_that("recommend_methods returns character vector", {
  exprs <- make_adaptive_exprs()
  recs <- recommend_methods(exprs)
  expect_type(recs, "character")
})

test_that("recommend_methods returns at most top_k methods", {
  exprs <- make_adaptive_exprs()
  recs <- recommend_methods(exprs, top_k = 2)
  expect_lte(length(recs), 2)
})

test_that("recommend_methods returns valid method names", {
  exprs <- make_adaptive_exprs()
  recs <- recommend_methods(exprs)
  valid_methods <- list_methods()
  for (r in recs) {
    expect_true(r %in% valid_methods, info = paste("Invalid method:", r))
  }
})

test_that("recommend_methods default top_k is 3", {
  exprs <- make_adaptive_exprs()
  recs <- recommend_methods(exprs)
  expect_lte(length(recs), 3)
  expect_gte(length(recs), 1)
})
