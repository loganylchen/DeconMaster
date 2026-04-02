# Tests for Bayesian uncertainty quantification

# Helper: create DeconvolutionResult objects
make_unc_result <- function(method_name, ncells = 5, nsamples = 3, seed = 42) {
  set.seed(seed)
  raw <- matrix(runif(ncells * nsamples), nrow = nsamples, ncol = ncells)
  fracs <- raw / rowSums(raw)
  colnames(fracs) <- paste0("CellType", seq_len(ncells))
  rownames(fracs) <- paste0("Sample", seq_len(nsamples))
  DeconvolutionResult(fractions = fracs, method = method_name)
}

make_unc_results_list <- function() {
  list(
    make_unc_result("cibersort", seed = 1),
    make_unc_result("epic", seed = 2),
    make_unc_result("quantiseq", seed = 3)
  )
}

# --- compute_consensus ---

test_that("compute_consensus returns a list with required elements", {
  results <- make_unc_results_list()
  cons <- compute_consensus(results, n_bootstrap = 100)
  expect_type(cons, "list")
  expect_true("point_estimate" %in% names(cons))
  expect_true("ci_lower" %in% names(cons))
  expect_true("ci_upper" %in% names(cons))
})

test_that("compute_consensus point_estimate is a matrix", {
  results <- make_unc_results_list()
  cons <- compute_consensus(results, n_bootstrap = 100)
  expect_true(is.matrix(cons$point_estimate))
})

test_that("compute_consensus CIs have correct dimensions", {
  results <- make_unc_results_list()
  cons <- compute_consensus(results, n_bootstrap = 100)
  expect_equal(dim(cons$ci_lower), dim(cons$point_estimate))
  expect_equal(dim(cons$ci_upper), dim(cons$point_estimate))
})

test_that("compute_consensus ci_lower <= point_estimate <= ci_upper", {
  results <- make_unc_results_list()
  cons <- compute_consensus(results, n_bootstrap = 100)
  expect_true(all(cons$ci_lower <= cons$point_estimate + 1e-10))
  expect_true(all(cons$point_estimate <= cons$ci_upper + 1e-10))
})

test_that("compute_consensus CIs are non-negative", {
  results <- make_unc_results_list()
  cons <- compute_consensus(results, n_bootstrap = 100)
  expect_true(all(cons$ci_lower >= -1e-10))
  expect_true(all(cons$ci_upper >= -1e-10))
})

test_that("compute_consensus point estimates sum to approximately 1", {
  results <- make_unc_results_list()
  cons <- compute_consensus(results, n_bootstrap = 100)
  row_sums <- rowSums(cons$point_estimate)
  expect_true(all(abs(row_sums - 1) < 0.05))
})

test_that("compute_consensus preserves sample names", {
  results <- make_unc_results_list()
  cons <- compute_consensus(results, n_bootstrap = 100)
  expect_equal(rownames(cons$point_estimate), paste0("Sample", 1:3))
})

test_that("compute_consensus preserves cell type names", {
  results <- make_unc_results_list()
  cons <- compute_consensus(results, n_bootstrap = 100)
  expect_equal(colnames(cons$point_estimate), paste0("CellType", 1:5))
})

test_that("compute_consensus with small bootstrap still works", {
  results <- make_unc_results_list()
  cons <- compute_consensus(results, n_bootstrap = 10)
  expect_type(cons, "list")
  expect_true(is.matrix(cons$point_estimate))
})

test_that("compute_consensus requires at least 2 results", {
  results <- list(make_unc_result("cibersort"))
  expect_error(compute_consensus(results))
})
