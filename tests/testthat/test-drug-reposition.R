testthat::test_that("ASGARD signatures map genes and retain the strongest duplicate", {
  interaction <- mock_interaction_result()
  effect <- interaction$celltype_results[["T cells"]]$effects$interaction
  effect <- rbind(
    effect,
    transform(effect[1, , drop = FALSE], gene = "GeneC", log2_fold_change = -2.5),
    transform(effect[1, , drop = FALSE], gene = "Unmapped"),
    transform(effect[1, , drop = FALSE], gene = "", log2_fold_change = 4),
    transform(effect[1, , drop = FALSE], gene = "GeneD", log2_fold_change = Inf)
  )
  interaction$celltype_results[["T cells"]]$effects$interaction <- effect
  gene_map <- c(GeneA = "HUMAN1", GeneB = "HUMAN2", GeneC = "HUMAN1")

  signatures <- scFactorial:::.scf_as_asgard_signatures(
    interaction, "interaction", gene_map
  )

  testthat::expect_named(signatures, "T cells")
  testthat::expect_identical(rownames(signatures[[1]]), c("HUMAN2", "HUMAN1"))
  testthat::expect_equal(signatures[[1]]["HUMAN1", "score"], -2.5)
  testthat::expect_equal(signatures[[1]]["HUMAN1", "P.Value"], effect$p_value[3])
  testthat::expect_true(all(is.finite(signatures[[1]]$score)))
  testthat::expect_false(anyDuplicated(rownames(signatures[[1]])) > 0L)
})

testthat::test_that("public signature builder returns ASGARD tables", {
  signatures <- scFactorial::build_drug_signatures(
    mock_interaction_result(), effect = "interaction"
  )
  testthat::expect_named(signatures, "T cells")
  testthat::expect_named(signatures[[1]], c("score", "P.Value", "adj.P.Val"))
})

testthat::test_that("ASGARD signature gene maps are validated", {
  interaction <- mock_interaction_result()
  testthat::expect_error(
    scFactorial:::.scf_as_asgard_signatures(
      interaction, "interaction", c(GeneA = "H1", GeneA = "H2")
    ),
    "unique"
  )
  testthat::expect_error(
    scFactorial:::.scf_as_asgard_signatures(interaction, "interaction", c("H1")),
    "named"
  )
})

testthat::test_that("drug repositioning rejects unknown case samples", {
  testthat::expect_error(
    scFactorial::run_drug_reposition(
      interaction = mock_interaction_result(),
      design = mock_design_summary(),
      tissue = "skin",
      cases = "not-a-sample",
      reference_profiles = list(),
      gctx_paths = list(gse92742 = "missing", gse70138 = "missing"),
      verbose = FALSE
    ),
    "absent from `design`"
  )
})

testthat::test_that("ASGARD aggregate results have stable score ordering", {
  raw <- data.frame(
    Drug.therapeutic.score = c(2, 2, 3),
    P.value = c(0.02, 0.01, 0.03),
    FDR = c(0.2, 0.1, 0.3),
    row.names = c("B", "A", "C")
  )
  result <- scFactorial:::.scf_standardize_asgard_aggregate(raw, "T cells", "skin")
  testthat::expect_identical(result$drug, c("C", "A", "B"))
})

testthat::test_that("unnamed ASGARD cell-type results recover signature names", {
  raw <- list(data.frame(drug = "A"), data.frame(drug = "B"))
  named <- scFactorial:::.scf_name_asgard_celltypes(raw, c("NKT", "Monocytes"))
  testthat::expect_identical(names(named), c("NKT", "Monocytes"))
  testthat::expect_error(
    scFactorial:::.scf_name_asgard_celltypes(raw[1], c("NKT", "Monocytes")),
    "one table"
  )
})
