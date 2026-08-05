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
  design <- check_design(seu, verbose = FALSE)

  testthat::expect_identical(design$status, "PASS")
  testthat::expect_false(design$balanced)
  testthat::expect_true(any(design$messages$level == "WARNING"))
})
