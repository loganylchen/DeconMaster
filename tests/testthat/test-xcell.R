# Tests for xCell implementation

# Helper: create expression matrix with xCell marker genes
make_xcell_exprs <- function(nsamples = 5) {
  marker_genes <- c(
    "CD3D", "CD3E", "CD2", "CD8A", "CD8B", "CD4",
    "CD19", "MS4A1", "CD79A", "CD79B", "PAX5",
    "NCAM1", "NKG7", "KLRD1", "KLRB1", "GNLY",
    "CD14", "CD68", "CSF1R", "CD163", "MARCO",
    "CD1C", "CLEC10A", "FCER1A", "ITGAX",
    "FOXP3", "IL2RA", "CTLA4",
    "PECAM1", "VWF", "CDH5", "ENG",
    "FAP", "PDGFRB", "ACTA2", "COL1A1",
    "EPCAM", "KRT18", "KRT19",
    "TPSAB1", "CPA3", "KIT", "HDC",
    "CD38", "SDC1", "XBP1",
    "MKI67", "TOP2A", "PCNA",
    "GZMB", "PRF1", "IFNG"
  )
  extra_genes <- paste0("Gene", seq_len(200))
  all_genes <- unique(c(marker_genes, extra_genes))

  mat <- matrix(abs(rnorm(length(all_genes) * nsamples, mean = 8, sd = 4)),
                nrow = length(all_genes), ncol = nsamples)
  rownames(mat) <- all_genes
  colnames(mat) <- paste0("Sample", seq_len(nsamples))
  mat
}

test_that("run_xcell returns a DeconvolutionResult", {
  exprs <- make_xcell_exprs()
  result <- run_xcell(exprs)
  expect_s3_class(result, "DeconvolutionResult")
})

test_that("run_xcell method name is xcell", {
  exprs <- make_xcell_exprs()
  result <- run_xcell(exprs)
  expect_equal(result$method, "xcell")
})

test_that("run_xcell returns at least 13 cell types", {
  exprs <- make_xcell_exprs()
  result <- run_xcell(exprs)
  expect_gte(ncol(result$fractions), 13)
})

test_that("run_xcell returns correct number of samples", {
  exprs <- make_xcell_exprs(nsamples = 3)
  result <- run_xcell(exprs)
  expect_equal(nrow(result$fractions), 3)
})

test_that("run_xcell scores are non-negative", {
  exprs <- make_xcell_exprs()
  result <- run_xcell(exprs)
  expect_true(all(result$fractions >= 0))
})

test_that("run_xcell sample names are preserved", {
  exprs <- make_xcell_exprs(nsamples = 4)
  result <- run_xcell(exprs)
  expect_equal(rownames(result$fractions), paste0("Sample", 1:4))
})

test_that("run_xcell cell type names are present", {
  exprs <- make_xcell_exprs()
  result <- run_xcell(exprs)
  expect_false(is.null(colnames(result$fractions)))
  expect_true(all(nchar(colnames(result$fractions)) > 0))
})

test_that("run_xcell rejects invalid input", {
  expect_error(run_xcell(data.frame(a = 1:3)))
})

test_that("run_xcell output is a numeric matrix", {
  exprs <- make_xcell_exprs()
  result <- run_xcell(exprs)
  expect_true(is.numeric(result$fractions))
  expect_true(is.matrix(result$fractions))
})

test_that("run_xcell scores are finite", {
  exprs <- make_xcell_exprs()
  result <- run_xcell(exprs)
  expect_true(all(is.finite(result$fractions)))
})
