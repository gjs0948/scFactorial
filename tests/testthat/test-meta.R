testthat::test_that("random-effects Meta applies BH across fitted genes", {
  testthat::skip_if_not_installed("metafor")
  meta_table <- data.frame(
    gene = rep(c("GeneA", "GeneB", "GeneC"), each = 3),
    beta = c(1, 1.2, 0.8, 0.2, -0.1, 0.1, -1, -1.1, -0.9),
    se = rep(0.25, 9),
    dataset = rep(c("ds1", "ds2", "ds3"), 3),
    stringsAsFactors = FALSE
  )
  observed <- run_random_effects_meta(meta_table, min_studies = 3)

  testthat::expect_equal(
    observed$summary$padj,
    stats::p.adjust(observed$summary$pvalue, method = "BH")
  )
  testthat::expect_identical(observed$p_adjust_method, "BH")
  testthat::expect_true(all(c("pvalue", "padj") %in% names(observed$summary)))
})

testthat::test_that("Meta P values receive cross-gene BH correction", {
  input <- data.frame(
    gene = c("GeneA", "GeneB", "GeneC"),
    pvalue = c(0.01, 0.04, 0.5)
  )
  observed <- scFactorial:::.adjust_meta_pvalues(input)
  testthat::expect_equal(
    observed$padj,
    stats::p.adjust(input$pvalue, method = "BH")
  )
})

testthat::test_that("Meta input uses interaction beta and lfcSE", {
  results <- list(
    ds1 = list(res_interaction = data.frame(
      gene = "GeneA", log2FoldChange = 1.2, lfcSE = 0.3
    )),
    ds2 = list(res_interaction = data.frame(
      gene = "GeneA", log2FoldChange = 0.8, lfcSE = 0.2
    ))
  )
  observed <- build_meta_table(results)
  testthat::expect_identical(observed$dataset, c("ds1", "ds2"))
  testthat::expect_equal(observed$beta, c(1.2, 0.8))
  testthat::expect_equal(observed$se, c(0.3, 0.2))
})
