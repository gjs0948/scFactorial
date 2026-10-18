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
  testthat::expect_identical(
    first$source$ranking_statistic,
    "deseq2_wald_statistic"
  )
  testthat::expect_error(
    scFactorial::run_enrichment(interaction, pathways, seed = -1, verbose = FALSE),
    "non-negative integer"
  )
})

testthat::test_that("single-study ranking uses directional model statistics", {
  deseq <- mock_effect_table()
  observed_deseq <- scFactorial:::.scf_interaction_rank(
    deseq, method = "DESeq2", ranking_statistic = "auto"
  )
  testthat::expect_identical(
    observed_deseq$statistics,
    scFactorial:::.scf_rank_table(deseq, "statistic")
  )
  testthat::expect_identical(
    observed_deseq$statistic_name,
    "deseq2_wald_statistic"
  )

  edger <- deseq
  edger$statistic <- c(9, 4)
  edger$test_df <- 1L
  observed_edger <- scFactorial:::.scf_interaction_rank(
    edger, method = "edgeR", ranking_statistic = "auto"
  )
  testthat::expect_equal(
    observed_edger$statistics,
    c(GeneA = 3, GeneB = -2)
  )
  testthat::expect_identical(
    observed_edger$statistic_name,
    "edger_signed_sqrt_f"
  )

  edger$test_df <- 2L
  testthat::expect_error(
    scFactorial:::.scf_interaction_rank(
      edger, method = "edgeR", ranking_statistic = "auto"
    ),
    "one-degree-of-freedom"
  )
})

testthat::test_that("cross-study enrichment comparison is descriptive", {
  first <- mock_enrichment_result()
  second <- mock_enrichment_result()
  second$results[["T cells"]]$nes <- -1.1
  second$results[["T cells"]]$fdr <- 0.2
  second$results[["T cells"]]$leading_edge <- I(list(c("GeneB", "GeneC")))

  observed <- compare_study_enrichment(
    list(study_a = first, study_b = second),
    min_studies = 2L
  )
  summary <- get_pathway_concordance(observed)
  overlap <- get_pathway_concordance(observed, "leading_edge_overlap")

  testthat::expect_s3_class(observed, "PathwayConcordanceResult")
  testthat::expect_identical(summary$consensus_direction, "Mixed")
  testthat::expect_equal(summary$direction_consistency, 0.5)
  testthat::expect_identical(
    summary$inference_scope,
    "descriptive_only_no_nes_meta"
  )
  testthat::expect_equal(overlap$n_shared, 1L)
  testthat::expect_equal(overlap$jaccard, 1 / 3)
  testthat::expect_identical(overlap$shared_genes[[1L]], "GeneB")
  testthat::expect_false(any(c("standard_error", "p_value") %in% names(summary)))
})
