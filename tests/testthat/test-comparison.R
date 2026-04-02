# Tests for comparison utilities

# Helper: create DeconvolutionResult objects for testing
make_test_result <- function(method_name, ncells = 5, nsamples = 3, seed = 42) {
  set.seed(seed)
  raw <- matrix(runif(ncells * nsamples), nrow = nsamples, ncol = ncells)
  fracs <- raw / rowSums(raw)
  colnames(fracs) <- paste0("CellType", seq_len(ncells))
  rownames(fracs) <- paste0("Sample", seq_len(nsamples))
  DeconvolutionResult(fractions = fracs, method = method_name)
}

make_results_list <- function(n_methods = 3) {
  methods <- c("cibersort", "epic", "quantiseq", "mcpcounter", "xcell")
  lapply(seq_len(n_methods), function(i) {
    make_test_result(methods[i], seed = i * 10)
  })
}

# --- compare_methods ---

test_that("compare_methods returns a correlation matrix", {
  results <- make_results_list(3)
  comp <- compare_methods(results)
  expect_true(is.matrix(comp))
  expect_equal(nrow(comp), 3)
  expect_equal(ncol(comp), 3)
})

test_that("compare_methods diagonal is 1", {
  results <- make_results_list(3)
  comp <- compare_methods(results)
  expect_true(all(abs(diag(comp) - 1) < 1e-10))
})

test_that("compare_methods is symmetric", {
  results <- make_results_list(3)
  comp <- compare_methods(results)
  expect_true(all(abs(comp - t(comp)) < 1e-10))
})

test_that("compare_methods uses method names as labels", {
  results <- make_results_list(3)
  comp <- compare_methods(results)
  expect_equal(rownames(comp), c("cibersort", "epic", "quantiseq"))
  expect_equal(colnames(comp), c("cibersort", "epic", "quantiseq"))
})

test_that("compare_methods values are between -1 and 1", {
  results <- make_results_list(3)
  comp <- compare_methods(results)
  expect_true(all(comp >= -1 & comp <= 1))
})

test_that("compare_methods requires at least 2 results", {
  results <- make_results_list(1)
  expect_error(compare_methods(results))
})

# --- consensus_fractions ---

test_that("consensus_fractions returns a matrix", {
  results <- make_results_list(3)
  cons <- consensus_fractions(results)
  expect_true(is.matrix(cons))
})

test_that("consensus_fractions rows sum to approximately 1", {
  results <- make_results_list(3)
  cons <- consensus_fractions(results)
  row_sums <- rowSums(cons)
  expect_true(all(abs(row_sums - 1) < 1e-6))
})

test_that("consensus_fractions accepts custom weights", {
  results <- make_results_list(3)
  weights <- c(0.5, 0.3, 0.2)
  cons <- consensus_fractions(results, weights = weights)
  expect_true(is.matrix(cons))
})

test_that("consensus_fractions is non-negative", {
  results <- make_results_list(3)
  cons <- consensus_fractions(results)
  expect_true(all(cons >= 0))
})

test_that("consensus_fractions preserves sample and cell type names", {
  results <- make_results_list(3)
  cons <- consensus_fractions(results)
  expect_false(is.null(rownames(cons)))
  expect_false(is.null(colnames(cons)))
})
