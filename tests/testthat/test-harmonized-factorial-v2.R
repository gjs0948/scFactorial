v2_path <- testthat::test_path("..", "..", "analysis", "harmonized_factorial_v2.R")
if (!file.exists(v2_path)) testthat::skip("v2 orchestration tests require the project-level analysis script")
source(v2_path)

testthat::test_that("v2 thresholds and STOP policy are explicit", {
  testthat::expect_identical(v2_status(c(Control = 3, ICB = 3, Partner = 3, Combination = 3)), "PASS")
  testthat::expect_identical(v2_status(c(Control = 2, ICB = 3, Partner = 3, Combination = 3)), "EXPLORATORY")
  testthat::expect_identical(v2_status(c(Control = 1, ICB = 3, Partner = 3, Combination = 3)), "STOP")
  tab <- v2_blank_inference(data.frame(p_value = 0.01, fdr = 0.02, log2_fold_change = 1))
  testthat::expect_true(all(is.na(tab[c("p_value", "fdr", "log2_fold_change")])))
})

testthat::test_that("v2 directional ranking rejects multi-df edgeR", {
  tab <- data.frame(gene = c("a", "b"), log2_fold_change = c(1, -1), statistic = c(4, 9), test_df = c(2, 2))
  testthat::expect_error(v2_run_fgsea(tab, list(path = letters[1:2]), "edgeR"), "1-df")
})

testthat::test_that("v2 program registry freezes all 438 mouse programs", {
  materials <- Sys.getenv("SCFACTORIAL_PROJECT_FILES",
    testthat::test_path("..", "..", "..", "2_scFactorial_project_files"))
  workbook <- file.path(materials, "02_reference_inputs", "gene_sets", "汇总免疫状态基因集_final.xlsx")
  testthat::skip_if_not(file.exists(workbook))
  reg <- v2_build_program_registry(workbook)
  testthat::expect_equal(nrow(reg), 438L)
  testthat::expect_true(all(reg$analysis_tier == "primary"))
  testthat::expect_true(all(reg$version == "fixed_programs_harmonized_v2.0.0"))
})

testthat::test_that("v2 pathway summaries are descriptive and preserve leading-edge overlap", {
  d <- data.frame(analysis_level = "target_subtype", cell_type = "CD8 T", pathway = "p",
    method = "edgeR", threshold = 50, collection = "Hallmark_mouse",
    study_id = c("a", "b"), nes = c(1, 2), p_value = c(.01, .2), fdr = c(.04, .2),
    leading_edge = c("A;B", "B;C"))
  x <- v2_pathway_summary(d)
  testthat::expect_identical(x$summary$inference_scope, "descriptive_only_no_nes_meta")
  testthat::expect_equal(x$overlaps$n_shared, 1)
  testthat::expect_equal(x$overlaps$jaccard, 1 / 3)
})
