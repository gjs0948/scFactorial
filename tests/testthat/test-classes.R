testthat::test_that("all stage objects inherit from the common result class", {
  objects <- list(
    mock_design_summary(),
    mock_pseudobulk(),
    mock_interaction_result(),
    mock_enrichment_result(),
    mock_drug_result(),
    mock_meta_result()
  )
  expected <- c(
    "DesignSummary", "PseudoBulk", "InteractionResult", "EnrichmentResult",
    "DrugResult", "MetaResult"
  )

  testthat::expect_identical(unname(vapply(objects, class, character(2))[1, ]), expected)
  testthat::expect_true(all(vapply(objects, inherits, logical(1), "scFactorialResult")))
  testthat::expect_true(all(vapply(objects, function(x) x$schema_version == "0.1.0", logical(1))))
})

testthat::test_that("status is derived from result content", {
  testthat::expect_identical(mock_design_summary(balanced = FALSE)$status, "PASS")
  testthat::expect_identical(mock_design_summary(fail = TRUE)$status, "FAIL")
  testthat::expect_identical(mock_pseudobulk()$status, "PASS")
  testthat::expect_identical(mock_pseudobulk(partial = TRUE)$status, "PARTIAL")
  testthat::expect_identical(mock_pseudobulk(fail = TRUE)$status, "FAIL")
  testthat::expect_identical(mock_drug_result(fail = TRUE)$status, "FAIL")
})

testthat::test_that("AnalysisResult combines stages and propagates status", {
  passing <- scFactorial:::.new_analysis_result(
    design = mock_design_summary(),
    pseudobulk = mock_pseudobulk(),
    interaction = mock_interaction_result(),
    enrichment = mock_enrichment_result()
  )
  partial <- scFactorial:::.new_analysis_result(
    design = mock_design_summary(),
    pseudobulk = mock_pseudobulk(partial = TRUE),
    interaction = mock_interaction_result()
  )
  failed <- scFactorial:::.new_analysis_result(
    design = mock_design_summary(fail = TRUE)
  )

  testthat::expect_s3_class(passing, "AnalysisResult")
  testthat::expect_identical(passing$status, "PASS")
  testthat::expect_identical(partial$status, "PARTIAL")
  testthat::expect_identical(failed$status, "FAIL")
})

testthat::test_that("validators reject malformed standardized tables", {
  interaction <- mock_interaction_result()
  interaction$celltype_results[[1]]$effects$interaction$fdr <- NULL
  testthat::expect_error(
    scFactorial:::validate_interaction_result(interaction),
    "fdr"
  )
})

testthat::test_that("objects do not nest their upstream stage", {
  testthat::expect_false(any(vapply(mock_pseudobulk(), inherits, logical(1), "DesignSummary")))
  testthat::expect_false(any(vapply(mock_interaction_result(), inherits, logical(1), "PseudoBulk")))
  testthat::expect_false(any(vapply(mock_meta_result(), inherits, logical(1), "InteractionResult")))
})

testthat::test_that("objects survive RDS serialization", {
  object <- mock_interaction_result()
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(object, path)
  restored <- readRDS(path)

  testthat::expect_s3_class(restored, "InteractionResult")
  testthat::expect_identical(restored$celltype_results[[1]]$effects, object$celltype_results[[1]]$effects)
  testthat::expect_s3_class(restored$celltype_results[[1]]$model, "mockDESeqDataSet")
})

testthat::test_that("print and summary remain compact", {
  object <- mock_interaction_result()
  printed <- testthat::capture_output(print(object))
  summarized <- summary(object)

  testthat::expect_match(printed, "InteractionResult")
  testthat::expect_false(grepl("GeneA", printed, fixed = TRUE))
  testthat::expect_s3_class(summarized, "summary.scFactorialResult")
  testthat::expect_identical(summarized$status, "PASS")
})

testthat::test_that("table conversion standardizes nested results", {
  interaction <- as.data.frame(mock_interaction_result())
  enrichment <- as.data.frame(mock_enrichment_result())
  meta <- as.data.frame(mock_meta_result())

  testthat::expect_identical(interaction$celltype, rep("T cells", 2))
  testthat::expect_true(all(c("gene", "log2_fold_change", "fdr") %in% names(interaction)))
  testthat::expect_true("leading_edge" %in% names(enrichment))
  testthat::expect_true(all(c("consensus_effect", "tau2", "i2") %in% names(meta)))
})
