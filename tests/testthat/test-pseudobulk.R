make_pseudobulk_fixture <- function(target_all_samples = TRUE) {
  samples <- paste0("sample_", seq_len(12))
  groups <- rep(c("Control", "ConditionA", "ConditionB", "Combination"), each = 3)
  cells <- paste0("cell", seq_len(24))
  counts <- Matrix::Matrix(
    matrix(rep(c(1, 2), 24), nrow = 2,
           dimnames = list(c("GeneA", "GeneB"), cells)),
    sparse = TRUE
  )
  seu <- SeuratObject::CreateSeuratObject(counts = counts)
  seu$sample_id <- rep(samples, each = 2)
  seu$cell_type <- if (target_all_samples) "Common" else
    c(rep("Target", 22), rep("Other", 2))
  seu$condition_group <- rep(groups, each = 2)
  seu
}

testthat::test_that("zero-cell samples fail strict cell-type QC", {
  testthat::skip_if_not_installed("Seurat")
  testthat::skip_if_not_installed("SeuratObject")
  seu <- make_pseudobulk_fixture(FALSE)
  design <- scFactorial::check_design(
    seu, sample_col = "sample_id", condition_col = "condition_group",
    celltype_col = "cell_type", verbose = FALSE
  )
  observed <- scFactorial::make_pseudobulk(
    seu, design, min_cells_per_sample = 1, min_total_cells = 1,
    verbose = FALSE
  )
  target_qc <- observed$celltype_qc[observed$celltype_qc$celltype == "Target", ]

  testthat::expect_false(target_qc$retained)
  testthat::expect_equal(target_qc$min_cells_in_sample, 0)
  testthat::expect_false("Target" %in% names(observed$counts))
})

testthat::test_that("pseudobulk preserves sample names containing underscores", {
  testthat::skip_if_not_installed("Seurat")
  testthat::skip_if_not_installed("SeuratObject")
  seu <- make_pseudobulk_fixture(TRUE)
  design <- scFactorial::check_design(
    seu, sample_col = "sample_id", condition_col = "condition_group",
    celltype_col = "cell_type", verbose = FALSE
  )
  observed <- scFactorial::make_pseudobulk(
    seu, design, min_cells_per_sample = 1, min_total_cells = 1,
    verbose = FALSE
  )

  testthat::expect_identical(
    colnames(observed$counts$Common), paste0("sample_", seq_len(12))
  )
})

testthat::test_that("eligible filtering excludes low-cell samples before aggregation", {
  testthat::skip_if_not_installed("SeuratObject")
  samples <- paste0("sample_", seq_len(16))
  groups <- rep(c("Control", "ConditionA", "ConditionB", "Combination"), each = 4)
  cells <- paste0("cell", seq_len(32))
  counts <- Matrix::Matrix(
    matrix(1, nrow = 2, ncol = 32, dimnames = list(c("GeneA", "GeneB"), cells)),
    sparse = TRUE
  )
  seu <- SeuratObject::CreateSeuratObject(counts = counts)
  seu$sample_id <- rep(samples, each = 2)
  seu$condition_group <- rep(groups, each = 2)
  seu$cell_type <- "Target"
  seu$cell_type[seu$sample_id == "sample_16" & seq_len(ncol(seu)) %% 2L == 0L] <- "Other"
  design <- scFactorial::check_design(
    seu, sample_col = "sample_id", condition_col = "condition_group",
    celltype_col = "cell_type", min_samples_per_condition = 3L, verbose = FALSE
  )

  observed <- scFactorial::make_pseudobulk(
    seu, design, min_cells_per_sample = 2L, min_total_cells = 1L,
    sample_filter = "eligible_by_celltype", min_samples_per_condition = 3L,
    celltypes = "Target", verbose = FALSE
  )

  testthat::expect_identical(observed$status, "PASS")
  testthat::expect_identical(colnames(observed$counts$Target), samples[-16])
  testthat::expect_identical(observed$celltype_sample_data$Target$sample, samples[-16])
  testthat::expect_false(observed$sample_qc$eligible[observed$sample_qc$sample == "sample_16"])
  testthat::expect_true(all(as.vector(observed$counts$Target) == 2))
})

testthat::test_that("pseudobulk columns follow design sample order and retain integer counts", {
  testthat::skip_if_not_installed("Seurat")
  testthat::skip_if_not_installed("SeuratObject")
  seu <- make_pseudobulk_fixture(TRUE)
  design <- scFactorial::check_design(
    seu, sample_col = "sample_id", condition_col = "condition_group",
    celltype_col = "cell_type", verbose = FALSE
  )
  design$sample_summary <- design$sample_summary[c(12:1), ]
  observed <- scFactorial::make_pseudobulk(
    seu, design, min_cells_per_sample = 1, min_total_cells = 1,
    verbose = FALSE
  )

  testthat::expect_identical(colnames(observed$counts$Common), design$sample_summary$sample)
  testthat::expect_true(all(observed$counts$Common >= 0))
  testthat::expect_false(anyNA(observed$counts$Common))
  testthat::expect_true(all(observed$counts$Common@x == round(observed$counts$Common@x)))
})

testthat::test_that("pseudobulk exactly matches direct single-cell sums", {
  testthat::skip_if_not_installed("Seurat")
  testthat::skip_if_not_installed("SeuratObject")
  seu <- make_pseudobulk_fixture(TRUE)
  design <- scFactorial::check_design(
    seu, sample_col = "sample_id", condition_col = "condition_group",
    celltype_col = "cell_type", verbose = FALSE
  )
  observed <- scFactorial::make_pseudobulk(
    seu, design, min_cells_per_sample = 1, min_total_cells = 1,
    verbose = FALSE
  )
  counts <- scFactorial:::.scf_get_assay_counts(seu, "RNA")
  cells <- rownames(seu[[]])[seu$cell_type == "Common" & seu$sample_id == "sample_1"]
  expected <- Matrix::rowSums(counts[, cells, drop = FALSE])

  testthat::expect_equal(
    as.vector(observed$counts$Common[, "sample_1"]),
    as.vector(expected)
  )
})

testthat::test_that("pseudobulk uses assay cell set instead of requiring every Seurat cell", {
  testthat::skip_if_not_installed("Seurat")
  testthat::skip_if_not_installed("SeuratObject")
  seu <- make_pseudobulk_fixture(TRUE)
  suppressWarnings(seu[["ALT"]] <- seu[["RNA"]])
  alt_counts <- scFactorial:::.scf_get_assay_counts(seu, "ALT")[, -1, drop = FALSE]
  suppressWarnings({
    seu[["ALT"]] <- SeuratObject::SetAssayData(
      seu[["ALT"]],
      layer = "counts",
      new.data = alt_counts
    )
  })
  design <- scFactorial::check_design(
    seu, sample_col = "sample_id", condition_col = "condition_group",
    celltype_col = "cell_type", verbose = FALSE
  )

  observed <- scFactorial::make_pseudobulk(
    seu, design, assay = "ALT", min_cells_per_sample = 1, min_total_cells = 1,
    verbose = FALSE
  )

  testthat::expect_true("Common" %in% names(observed$counts))
  testthat::expect_identical(colnames(observed$counts$Common), design$sample_summary$sample)
})
