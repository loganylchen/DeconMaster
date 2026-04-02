# Tests for MCP-counter implementation

# Helper: create expression matrix with MCP-counter marker genes
make_mcp_exprs <- function(nsamples = 5) {
  marker_genes <- c(
    "CD3D", "CD3E", "CD2", "CD8A", "CD8B",
    "GZMB", "NKG7", "KLRD1", "NCAM1", "KLRB1",
    "CD19", "MS4A1", "CD79A", "CD79B",
    "CD14", "CD68", "CSF1R",
    "CD1C", "CLEC10A", "FCER1A",
    "PECAM1", "VWF", "CDH5",
    "FAP", "PDGFRB", "ACTA2",
    "TPSAB1", "CPA3", "KIT"
  )
  extra_genes <- paste0("Gene", seq_len(200))
  all_genes <- unique(c(marker_genes, extra_genes))

  mat <- matrix(abs(rnorm(length(all_genes) * nsamples, mean = 5, sd = 3)),
                nrow = length(all_genes), ncol = nsamples)
  rownames(mat) <- all_genes
  colnames(mat) <- paste0("Sample", seq_len(nsamples))
  mat
}

test_that("run_mcpcounter returns a DeconvolutionResult", {
  exprs <- make_mcp_exprs()
  result <- run_mcpcounter(exprs)
  expect_s3_class(result, "DeconvolutionResult")
})

test_that("run_mcpcounter method name is mcpcounter", {
  exprs <- make_mcp_exprs()
  result <- run_mcpcounter(exprs)
  expect_equal(result$method, "mcpcounter")
})

test_that("run_mcpcounter returns 8 cell types", {
  exprs <- make_mcp_exprs()
  result <- run_mcpcounter(exprs)
  expect_equal(ncol(result$fractions), 8)
})

test_that("run_mcpcounter returns correct number of samples", {
  exprs <- make_mcp_exprs(nsamples = 3)
  result <- run_mcpcounter(exprs)
  expect_equal(nrow(result$fractions), 3)
})

test_that("run_mcpcounter scores are non-negative", {
  exprs <- make_mcp_exprs()
  result <- run_mcpcounter(exprs)
  expect_true(all(result$fractions >= 0))
})

test_that("run_mcpcounter sample names are preserved", {
  exprs <- make_mcp_exprs(nsamples = 4)
  result <- run_mcpcounter(exprs)
  expect_equal(rownames(result$fractions), paste0("Sample", 1:4))
})

test_that("run_mcpcounter cell type names are present", {
  exprs <- make_mcp_exprs()
  result <- run_mcpcounter(exprs)
  expect_false(is.null(colnames(result$fractions)))
  expect_true(all(nchar(colnames(result$fractions)) > 0))
})

test_that("run_mcpcounter rejects invalid input", {
  expect_error(run_mcpcounter(data.frame(a = 1:3)))
})

test_that("run_mcpcounter output is a numeric matrix", {
  exprs <- make_mcp_exprs()
  result <- run_mcpcounter(exprs)
  expect_true(is.numeric(result$fractions))
  expect_true(is.matrix(result$fractions))
})

test_that("run_mcpcounter scores are finite", {
  exprs <- make_mcp_exprs()
  result <- run_mcpcounter(exprs)
  expect_true(all(is.finite(result$fractions)))
})
