testthat::test_that("positive score aggregation follows ASGARD weighting", {
  celltype <- data.frame(
    drug = c("DrugA", "DrugA", "DrugB"),
    cell_type = c("NKT", "Monocytes", "NKT"),
    cluster_proportion = c(0.6, 0.4, 0.6),
    getdrug_p_value = c(0.01, 0.02, 0.05),
    getdrug_fdr = c(0.1, 0.2, 0.1),
    significant_degs = c(10L, 10L, 10L),
    overlapping_genes = c(10L, 8L, 10L),
    same_direction_genes = c(8L, 4L, 2L),
    reverse_direction_genes = c(2L, 3L, 8L),
    zero_response_genes = c(0L, 1L, 0L),
    same_direction_ratio = c(0.8, 0.5, 0.2),
    score_contribution = c(
      0.6 * -log10(0.1) * 0.8,
      0.4 * -log10(0.2) * 0.5,
      0.6 * -log10(0.1) * 0.2
    )
  )

  result <- scFactorial:::.scf_aggregate_positive_scores(celltype, "skin")

  testthat::expect_identical(result$drug, c("DrugA", "DrugB"))
  testthat::expect_equal(
    result$positive_simulation_score[result$drug == "DrugA"],
    sum(celltype$score_contribution[1:2])
  )
  testthat::expect_equal(
    result$combined_p_value[result$drug == "DrugA"],
    stats::pchisq(-2 * sum(log(c(0.01, 0.02))), df = 4, lower.tail = FALSE)
  )
  testthat::expect_equal(result$direction_consistency[result$drug == "DrugA"], 0.5)
})

testthat::test_that("positive direction partitions every overlapping gene", {
  counts <- scFactorial:::.scf_positive_direction_counts(
    effect = c(1, 1, 1, -2, -1),
    response = c(2, -3, 0, -2, 1)
  )

  testthat::expect_equal(counts$same_direction_ratio, 0.4)
  testthat::expect_equal(
    counts$same_direction_genes + counts$reverse_direction_genes +
      counts$zero_response_genes,
    counts$overlapping_genes
  )
})

testthat::test_that("Fisher combination handles zero, invalid, and single p values", {
  testthat::expect_equal(scFactorial:::.scf_combine_fisher(0.03), 0.03)
  testthat::expect_true(is.na(scFactorial:::.scf_combine_fisher(c(0, NA))))
  testthat::expect_equal(
    scFactorial:::.scf_combine_fisher(c(0.01, 0.02, NA)),
    stats::pchisq(-2 * sum(log(c(0.01, 0.02))), 4, lower.tail = FALSE)
  )
})

testthat::test_that("positive score FDR weights are finite and reject invalid values", {
  testthat::expect_equal(scFactorial:::.scf_positive_fdr_weight(0.1), 1)
  testthat::expect_equal(scFactorial:::.scf_positive_fdr_weight(NA_real_), 0)
  testthat::expect_equal(scFactorial:::.scf_positive_fdr_weight(1.1), 0)
  testthat::expect_true(is.finite(scFactorial:::.scf_positive_fdr_weight(0)))
})
