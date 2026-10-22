testthat::test_that("meta analysis applies BH across genes within each cell type", {
  testthat::skip_if_not_installed("metafor")
  interactions <- stats::setNames(
    lapply(seq_len(3), function(study) {
      value <- mock_interaction_result()
      table <- value$celltype_results[["T cells"]]$effects$interaction
      table$log2_fold_change <- table$log2_fold_change + study / 20
      table$statistic <- table$log2_fold_change / table$standard_error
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
  testthat::expect_length(observed$celltype_results[["T cells"]]$leave_one_out, 0L)
})

testthat::test_that("gene meta rejects ambiguous or mismatched precision and exploratory rows", {
  studies <- list(a = mock_interaction_result(), b = mock_interaction_result(), c = mock_interaction_result())
  bad <- studies
  bad$a$method <- "edgeR"
  testthat::expect_error(meta_interaction(bad, verbose = FALSE), "requires DESeq2")
  bad <- studies
  bad$a$celltype_results[[1]]$effects$interaction$log2_fold_change <- c(.6, -.4)
  testthat::expect_error(meta_interaction(bad, verbose = FALSE), "do not mix shrunk")
  bad <- studies
  bad$a$celltype_results[[1]]$effects$interaction$effect_source <- NULL
  testthat::expect_error(meta_interaction(bad, verbose = FALSE), "Cannot verify")
  studies$a$celltype_results[[1]]$effects$interaction$model_status <- "EXPLORATORY"
  studies$b$celltype_results[[1]]$effects$interaction$model_status <- "PASS"
  studies$c$celltype_results[[1]]$effects$interaction$model_status <- "PASS"
  meta <- meta_interaction(studies, verbose = FALSE)
  testthat::expect_length(meta$celltype_results, 0L)
})
