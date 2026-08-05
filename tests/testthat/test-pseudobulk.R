testthat::test_that("zero-cell samples fail strict cell-type QC", {
  testthat::skip_if_not_installed("Seurat")
  testthat::skip_if_not_installed("SeuratObject")

  cells <- paste0("cell", seq_len(8))
  counts <- Matrix::Matrix(matrix(
    rep(c(1, 2), 8),
    nrow = 2,
    dimnames = list(c("GeneA", "GeneB"), cells)
  ), sparse = TRUE)
  seu <- SeuratObject::CreateSeuratObject(counts = counts)
  seu$sample_id <- rep(paste0("sample_", 1:4), each = 2)
  seu$cell_type <- c(rep("Target", 6), rep("Other", 2))
  seu$treatment_group <- rep(
    c("Control", "ICB", "Partner", "Combination"),
    each = 2
  )

  metadata <- prepare_factorial_metadata(
    seu,
    sample_col = "sample_id",
    celltype_col = "cell_type",
    treatment_col = "treatment_group"
  )
  observed <- make_pseudobulk(
    seu,
    metadata,
    min_cells_per_sample = 1,
    min_total_cells = 1
  )
  target_qc <- observed$qc[observed$qc$celltype == "Target", ]

  testthat::expect_false(target_qc$retained)
  testthat::expect_equal(target_qc$min_cells_in_sample, 0)
  testthat::expect_false("Target" %in% names(observed$pseudobulk))
})

testthat::test_that("pseudobulk preserves sample names containing underscores", {
  testthat::skip_if_not_installed("Seurat")
  testthat::skip_if_not_installed("SeuratObject")

  cells <- paste0("cell", seq_len(8))
  counts <- Matrix::Matrix(matrix(
    rep(c(1, 2), 8),
    nrow = 2,
    dimnames = list(c("GeneA", "GeneB"), cells)
  ), sparse = TRUE)
  seu <- SeuratObject::CreateSeuratObject(counts = counts)
  seu$sample_id <- rep(paste0("sample_", 1:4), each = 2)
  seu$cell_type <- "Common"
  seu$treatment_group <- rep(
    c("Control", "ICB", "Partner", "Combination"),
    each = 2
  )

  metadata <- prepare_factorial_metadata(
    seu,
    sample_col = "sample_id",
    celltype_col = "cell_type",
    treatment_col = "treatment_group"
  )
  observed <- make_pseudobulk(
    seu,
    metadata,
    min_cells_per_sample = 1,
    min_total_cells = 1
  )

  testthat::expect_identical(
    colnames(observed$pseudobulk$Common),
    paste0("sample_", 1:4)
  )
})
