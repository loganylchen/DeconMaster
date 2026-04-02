# Tests for CIBERSORT implementation using e1071::svm

# Helper: create expression matrix with known marker genes
make_cibersort_exprs <- function(nsamples = 5) {
  # Include LM22 marker genes to ensure overlap with signature matrix
  marker_genes <- c(
    "CD2", "CD3D", "CD3E", "CD8A", "CD8B", "CD19", "MS4A1", "CD79A",
    "NCAM1", "NKG7", "KLRD1", "CD14", "CD68", "CSF1R", "ITGAM",
    "CD1C", "CLEC10A", "FCGR3A", "FCER1A", "IL3RA", "IRF7",
    "FOXP3", "IL2RA", "CD4", "GZMB", "PRF1", "CCR7", "SELL",
    "HLA-DRA", "HLA-DRB1", "CD38", "SDC1"
  )
  extra_genes <- paste0("Gene", seq_len(200))
  all_genes <- unique(c(marker_genes, extra_genes))

  mat <- matrix(abs(rnorm(length(all_genes) * nsamples, mean = 8, sd = 3)),
                nrow = length(all_genes), ncol = nsamples)
  rownames(mat) <- all_genes
  colnames(mat) <- paste0("Sample", seq_len(nsamples))
  mat
}

test_that("run_cibersort returns a DeconvolutionResult", {
  exprs <- make_cibersort_exprs()
  result <- run_cibersort(exprs)
  expect_s3_class(result, "DeconvolutionResult")
})

test_that("run_cibersort method name is cibersort", {
  exprs <- make_cibersort_exprs()
  result <- run_cibersort(exprs)
  expect_equal(result$method, "cibersort")
})

test_that("run_cibersort fractions sum to approximately 1", {
  exprs <- make_cibersort_exprs()
  result <- run_cibersort(exprs)
  row_sums <- rowSums(result$fractions)
  expect_true(all(abs(row_sums - 1) < 1e-6))
})

test_that("run_cibersort fractions are non-negative", {
  exprs <- make_cibersort_exprs()
  result <- run_cibersort(exprs)
  expect_true(all(result$fractions >= 0))
})

test_that("run_cibersort returns correct number of samples", {
  exprs <- make_cibersort_exprs(nsamples = 3)
  result <- run_cibersort(exprs)
  expect_equal(nrow(result$fractions), 3)
})

test_that("run_cibersort returns 22 cell types with default signature", {
  exprs <- make_cibersort_exprs()
  result <- run_cibersort(exprs)
  expect_equal(ncol(result$fractions), 22)
})

test_that("run_cibersort accepts custom signature matrix", {
  exprs <- make_cibersort_exprs()
  # Create a small custom signature matrix
  common_genes <- rownames(exprs)[1:50]
  sig <- matrix(abs(rnorm(50 * 3)), nrow = 50, ncol = 3)
  rownames(sig) <- common_genes
  colnames(sig) <- c("TypeA", "TypeB", "TypeC")
  result <- run_cibersort(exprs, signature_matrix = sig)
  expect_equal(ncol(result$fractions), 3)
})

test_that("run_cibersort sample names are preserved", {
  exprs <- make_cibersort_exprs(nsamples = 4)
  result <- run_cibersort(exprs)
  expect_equal(rownames(result$fractions), paste0("Sample", 1:4))
})

test_that("run_cibersort rejects invalid input", {
  expect_error(run_cibersort(data.frame(a = 1:3)))
})

test_that("run_cibersort fractions values are between 0 and 1", {
  exprs <- make_cibersort_exprs()
  result <- run_cibersort(exprs)
  expect_true(all(result$fractions >= 0 & result$fractions <= 1))
})
