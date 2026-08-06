testthat::test_that("enrichment is reproducible without changing caller RNG state", {
  testthat::skip_if_not_installed("fgsea")
  interaction <- mock_interaction_result()
  pathways <- list(all_genes = c("GeneA", "GeneB"))

  set.seed(42L)
  before <- .Random.seed
  first <- scFactorial::run_enrichment(
    interaction,
    gene_sets = pathways,
    min_size = 1L,
    max_size = 10L,
    seed = 7L,
    verbose = FALSE
  )
  testthat::expect_identical(.Random.seed, before)
  second <- scFactorial::run_enrichment(
    interaction,
    gene_sets = pathways,
    min_size = 1L,
    max_size = 10L,
    seed = 7L,
    verbose = FALSE
  )

  testthat::expect_equal(first$results, second$results, tolerance = 0)
  testthat::expect_identical(first$parameters$seed, 7L)
  testthat::expect_error(
    scFactorial::run_enrichment(interaction, pathways, seed = -1, verbose = FALSE),
    "non-negative integer"
  )
})
