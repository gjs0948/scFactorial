testthat::test_that("interaction DEG annotation preserves the existing cutoffs", {
  input <- data.frame(
    gene = c("up", "down", "small", "missing"),
    log2FoldChange = c(1.5, -2, 0.5, 3),
    padj = c(0.01, 0.02, 0.001, NA_real_)
  )
  observed <- scFactorial:::annotate_interaction_deg(input)
  testthat::expect_identical(observed$significant, c(TRUE, TRUE, FALSE, FALSE))
  testthat::expect_identical(observed$direction, c("Up", "Down", "NS", "NS"))
})
