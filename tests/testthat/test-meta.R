testthat::test_that("meta analysis applies BH across genes within each cell type", {
  testthat::skip_if_not_installed("metafor")
  interactions <- stats::setNames(
    lapply(seq_len(3), function(study) {
      value <- mock_interaction_result()
      table <- value$celltype_results[["T cells"]]$effects$interaction
      table$log2_fold_change <- table$log2_fold_change + study / 20
      value$celltype_results[["T cells"]]$effects$interaction <- table
      value
    }),
    paste0("study", seq_len(3))
  )
  observed <- meta_interaction(interactions, verbose = FALSE)
  summary <- observed$celltype_results[["T cells"]]$summary

  testthat::expect_equal(
    summary$fdr,
    stats::p.adjust(summary$p_value, method = "BH")
  )
  testthat::expect_identical(observed$parameters$p_adjust_method, "BH")
})
