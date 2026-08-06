testthat::test_that("public accessors expose stage data without object internals", {
  interaction <- mock_interaction_result()
  testthat::expect_identical(result_status(interaction), "PASS")
  testthat::expect_named(get_effects(interaction), "T cells")
  testthat::expect_named(get_models(interaction), "T cells")
  testthat::expect_named(get_counts(mock_pseudobulk()), "T cells")
  testthat::expect_named(get_meta(mock_meta_result()), "T cells")
})

testthat::test_that("failed stages produce valid short-circuited analyses", {
  failed_design <- scFactorial:::.new_analysis_result(mock_design_summary(fail = TRUE))
  failed_pseudobulk <- scFactorial:::.new_analysis_result(
    mock_design_summary(), pseudobulk = mock_pseudobulk(fail = TRUE)
  )
  testthat::expect_identical(failed_design$status, "FAIL")
  testthat::expect_identical(failed_pseudobulk$status, "FAIL")
})

testthat::test_that("result IO validates restored objects", {
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  save_scfactorial(mock_interaction_result(), path)
  testthat::expect_s3_class(read_scfactorial(path), "InteractionResult")
})

testthat::test_that("optional stages can be attached explicitly", {
  analysis <- scFactorial:::.new_analysis_result(
    mock_design_summary(), mock_pseudobulk(), mock_interaction_result()
  )
  updated <- add_analysis_stage(analysis, mock_enrichment_result())
  testthat::expect_s3_class(updated$enrichment, "EnrichmentResult")
  testthat::expect_true("messages" %in% names(updated))
  testthat::expect_error(
    add_analysis_stage(updated, mock_enrichment_result()), "overwrite"
  )
})
