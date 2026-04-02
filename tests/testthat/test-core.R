# Test core classes and validation for DeconMaster
# Tests for DeconvolutionResult S3 class and input validation

# Helper: create a simple gene expression matrix
make_test_exprs <- function(ngenes = 100, nsamples = 5) {
  mat <- matrix(abs(rnorm(ngenes * nsamples, mean = 10, sd = 5)),
                nrow = ngenes, ncol = nsamples)
  rownames(mat) <- paste0("Gene", seq_len(ngenes))
  colnames(mat) <- paste0("Sample", seq_len(nsamples))
  mat
}

# Helper: create a valid fractions matrix
make_test_fractions <- function(ncells = 5, nsamples = 3) {
  raw <- matrix(runif(ncells * nsamples), nrow = nsamples, ncol = ncells)
  fracs <- raw / rowSums(raw)
  colnames(fracs) <- paste0("CellType", seq_len(ncells))
  rownames(fracs) <- paste0("Sample", seq_len(nsamples))
  fracs
}

# --- DeconvolutionResult creation ---

test_that("DeconvolutionResult can be created with valid inputs", {
  fracs <- make_test_fractions()
  result <- DeconvolutionResult(
    fractions = fracs,
    method = "cibersort",
    metadata = list(pvalue = 0.05)
  )
  expect_s3_class(result, "DeconvolutionResult")
})

test_that("DeconvolutionResult stores fractions correctly", {
  fracs <- make_test_fractions(ncells = 4, nsamples = 2)
  result <- DeconvolutionResult(fractions = fracs, method = "epic")
  expect_equal(result$fractions, fracs)
})

test_that("DeconvolutionResult stores method name", {
  fracs <- make_test_fractions()
  result <- DeconvolutionResult(fractions = fracs, method = "xcell")
  expect_equal(result$method, "xcell")
})

test_that("DeconvolutionResult stores metadata", {
  fracs <- make_test_fractions()
  meta <- list(rmse = 0.01, correlation = 0.95)
  result <- DeconvolutionResult(fractions = fracs, method = "test", metadata = meta)
  expect_equal(result$metadata$rmse, 0.01)
  expect_equal(result$metadata$correlation, 0.95)
})

test_that("DeconvolutionResult has default empty metadata", {
  fracs <- make_test_fractions()
  result <- DeconvolutionResult(fractions = fracs, method = "test")
  expect_type(result$metadata, "list")
  expect_length(result$metadata, 0)
})

test_that("DeconvolutionResult requires fractions to be a matrix", {
  expect_error(
    DeconvolutionResult(fractions = data.frame(a = 1:3), method = "test"),
    "matrix"
  )
})

test_that("DeconvolutionResult requires method to be a string", {
  fracs <- make_test_fractions()
  expect_error(
    DeconvolutionResult(fractions = fracs, method = 123),
    "character"
  )
})

test_that("DeconvolutionResult requires non-empty method name", {
  fracs <- make_test_fractions()
  expect_error(
    DeconvolutionResult(fractions = fracs, method = ""),
    "non-empty"
  )
})

test_that("DeconvolutionResult fractions have correct dimensions", {
  fracs <- make_test_fractions(ncells = 6, nsamples = 4)
  result <- DeconvolutionResult(fractions = fracs, method = "test")
  expect_equal(nrow(result$fractions), 4)
  expect_equal(ncol(result$fractions), 6)
})

test_that("DeconvolutionResult fractions have row and column names", {
  fracs <- make_test_fractions()
  result <- DeconvolutionResult(fractions = fracs, method = "test")
  expect_false(is.null(rownames(result$fractions)))
  expect_false(is.null(colnames(result$fractions)))
})

# --- print and summary methods ---

test_that("print.DeconvolutionResult produces output", {
  fracs <- make_test_fractions(ncells = 3, nsamples = 2)
  result <- DeconvolutionResult(fractions = fracs, method = "cibersort")
  expect_output(print(result), "DeconvolutionResult")
  expect_output(print(result), "cibersort")
})

test_that("summary.DeconvolutionResult returns summary info", {
  fracs <- make_test_fractions(ncells = 4, nsamples = 3)
  result <- DeconvolutionResult(fractions = fracs, method = "epic")
  summ <- summary(result)
  expect_type(summ, "list")
  expect_true("method" %in% names(summ))
  expect_true("n_samples" %in% names(summ))
  expect_true("n_celltypes" %in% names(summ))
})

test_that("summary reports correct sample and cell type counts", {
  fracs <- make_test_fractions(ncells = 5, nsamples = 7)
  result <- DeconvolutionResult(fractions = fracs, method = "test")
  summ <- summary(result)
  expect_equal(summ$n_samples, 7)
  expect_equal(summ$n_celltypes, 5)
})

# --- validate_input ---

test_that("validate_input accepts valid matrix", {
  exprs <- make_test_exprs()
  expect_silent(validate_input(exprs))
})

test_that("validate_input rejects non-matrix input", {
  expect_error(validate_input(data.frame(a = 1:3)), "matrix")
})

test_that("validate_input rejects matrix without rownames", {
  mat <- matrix(1:12, nrow = 3)
  colnames(mat) <- paste0("S", 1:4)
  expect_error(validate_input(mat), "rownames")
})

test_that("validate_input rejects matrix without colnames", {
  mat <- matrix(1:12, nrow = 3)
  rownames(mat) <- paste0("G", 1:3)
  expect_error(validate_input(mat), "colnames")
})

test_that("validate_input rejects matrix with negative values", {
  exprs <- make_test_exprs()
  exprs[1, 1] <- -5
  expect_error(validate_input(exprs), "negative")
})

test_that("validate_input rejects matrix with NA values", {
  exprs <- make_test_exprs()
  exprs[2, 2] <- NA
  expect_error(validate_input(exprs), "NA|missing")
})

test_that("validate_input rejects matrix with too few genes", {
  mat <- matrix(abs(rnorm(6)), nrow = 2, ncol = 3)
  rownames(mat) <- paste0("G", 1:2)
  colnames(mat) <- paste0("S", 1:3)
  expect_error(validate_input(mat), "genes")
})

test_that("validate_input returns TRUE for valid input", {
  exprs <- make_test_exprs()
  expect_true(validate_input(exprs))
})
