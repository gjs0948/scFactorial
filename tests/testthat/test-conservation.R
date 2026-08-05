testthat::test_that("gene conservation reproduces the existing score", {
  logfc <- data.frame(gene = "GeneA", ds1 = 2, ds2 = 1, ds3 = -1)
  padj <- data.frame(gene = "GeneA", ds1 = 0.01, ds2 = 0.01, ds3 = 0.5)
  observed <- scFactorial:::find_conserved_genes(logfc, padj, min_datasets = 3)

  expected <- mean(c(2, 1, -1)) * (2 / 3)^2 * (1 + 2)
  testthat::expect_equal(observed$conservation_score, round(expected, 4))
  testthat::expect_identical(observed$direction, "Up")
  testthat::expect_identical(observed$n_sig, 2)
})
