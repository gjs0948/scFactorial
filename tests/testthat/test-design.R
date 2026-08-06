testthat::test_that("condition mappings produce the canonical factorial design", {
  observed <- scFactorial:::.scf_map_conditions(
    c("vehicle", "anti_pd1", "drug", "combo"),
    c(
      vehicle = "Control", anti_pd1 = "ConditionA",
      drug = "ConditionB", combo = "Combination"
    )
  )
  testthat::expect_identical(observed, scFactorial:::.scf_condition_levels)
})

testthat::test_that("unknown conditions remain unmapped for design QC", {
  observed <- scFactorial:::.scf_map_conditions(c("Control", "unknown"))
  testthat::expect_identical(observed, c("Control", NA_character_))
})

testthat::test_that("unbalanced valid designs pass with a warning", {
  testthat::skip_if_not_installed("SeuratObject")
  samples <- paste0("s", seq_len(13))
  groups <- c(rep("Control", 4), rep("ConditionA", 3),
              rep("ConditionB", 3), rep("Combination", 3))
  cells <- paste0("cell", seq_along(samples))
  counts <- Matrix::Matrix(
    matrix(1L, nrow = 2L, ncol = length(cells),
           dimnames = list(c("GeneA", "GeneB"), cells)),
    sparse = TRUE
  )
  seu <- SeuratObject::CreateSeuratObject(counts)
  seu$sample <- samples
  seu$condition <- groups
  seu$celltype <- "T cells"
  design <- scFactorial::check_design(seu, verbose = FALSE)

  testthat::expect_identical(design$status, "PASS")
  testthat::expect_false(design$balanced)
  testthat::expect_true(any(design$messages$level == "WARNING"))
})

testthat::test_that("empty condition values fail metadata completeness QC", {
  testthat::skip_if_not_installed("SeuratObject")
  counts <- Matrix::Matrix(
    matrix(1L, nrow = 2L, ncol = 4L,
           dimnames = list(c("GeneA", "GeneB"), paste0("cell", 1:4))),
    sparse = TRUE
  )
  seu <- SeuratObject::CreateSeuratObject(counts)
  seu$sample <- paste0("s", 1:4)
  seu$condition <- c("Control", "ConditionA", "", "Combination")
  seu$celltype <- "T cells"

  design <- scFactorial::check_design(seu, verbose = FALSE)
  row <- design$qc[design$qc$check == "complete_metadata", ]

  testthat::expect_identical(design$status, "FAIL")
  testthat::expect_false(row$passed)
  testthat::expect_identical(row$observed, "1")
})

testthat::test_that("design summaries preserve exact cell totals", {
  testthat::skip_if_not_installed("SeuratObject")
  samples <- paste0("s", 1:12)
  groups <- rep(scFactorial:::.scf_condition_levels, each = 3)
  cells <- paste0("cell", seq_len(24))
  counts <- Matrix::Matrix(
    matrix(1L, nrow = 2L, ncol = length(cells),
           dimnames = list(c("GeneA", "GeneB"), cells)),
    sparse = TRUE
  )
  seu <- SeuratObject::CreateSeuratObject(counts)
  seu$sample <- rep(samples, each = 2)
  seu$condition <- rep(groups, each = 2)
  seu$celltype <- rep(c("T cells", "B cells"), length.out = length(cells))

  design <- scFactorial::check_design(seu, verbose = FALSE)

  testthat::expect_equal(sum(design$design_table$n_cells), ncol(seu))
  testthat::expect_equal(sum(design$sample_summary$n_cells), ncol(seu))
  testthat::expect_equal(sum(design$celltype_summary$n_cells), ncol(seu))
  testthat::expect_true(all(design$qc$passed[design$qc$check %in% c(
    "design_table_matches_cells",
    "celltype_summary_matches_cells",
    "sample_cells_match_annotations"
  )]))
})
