matrix_input_fixture <- function(n = 3L) {
  group <- rep(0:3, each = n)
  md <- data.frame(sample_id = paste0("s", seq_along(group)),
    factor_A = group %% 2L, factor_B = group %/% 2L,
    subject_id = paste0("animal", seq_along(group)), n_cells = 100L)
  set.seed(20261016)
  counts <- matrix(stats::rnbinom(300 * nrow(md), mu = 100, size = 5), 300,
    dimnames = list(paste0("g", 1:300), md$sample_id))
  list(md = md, counts = counts)
}

audit_fixture <- function(md, ...) audit_sample_design(md,
  independent_samples = TRUE, independence_source = "known simulated individuals", verbose = FALSE, ...)

matrix_fixture <- function(counts, md, ...) pseudobulk_from_matrix(counts, md,
  independent_samples = TRUE, independence_source = "known simulated individuals", verbose = FALSE, ...)

test_that("independence must be declared with a source, not inferred from unique IDs", {
  f <- matrix_input_fixture()
  a <- audit_sample_design(f$md, verbose = FALSE)
  expect_identical(a$audit_status, "STOP")
  expect_match(a$audit$reason, "independent_sampling")
  a <- audit_sample_design(f$md, independent_samples = TRUE, verbose = FALSE)
  expect_identical(a$audit_status, "STOP")
  a <- audit_fixture(f$md)
  expect_identical(a$audit_status, "PASS")
  expect_identical(a$status, "PASS")
  expect_equal(unlist(a$audit[c("n_control", "n_condition_a", "n_condition_b", "n_combination")]),
    c(n_control = 3L, n_condition_a = 3L, n_condition_b = 3L, n_combination = 3L))
  expect_identical(a$audit$batch_qc, "not_assessed")
  expect_true(any(!get_qc(a)$passed & get_qc(a)$check == "batch_assessment"))
})

test_that("filtering is followed by per-group re-audit and STOP is not fitted", {
  f <- matrix_input_fixture()
  f$md$n_cells[1:2] <- 20L
  a <- audit_fixture(f$md)
  expect_identical(a$audit_status, "STOP")
  expect_equal(a$audit$n_control, 1L)
  pb <- matrix_fixture(f$counts, f$md)
  expect_identical(pb$status, "FAIL")
  expect_length(pb$counts, 0)
  expect_identical(pb$design_audit$audit_status, "STOP")
  expect_error(fit_interaction(pb, method = "edgeR", verbose = FALSE), "FAIL")
  expect_false(any(pb$sample_qc$retained))
})

test_that("two replicates require explicit exploratory admission and remain labeled", {
  f <- matrix_input_fixture(2L)
  expect_identical(audit_fixture(f$md)$audit_status, "EXPLORATORY")
  pb <- matrix_fixture(f$counts, f$md)
  expect_identical(pb$status, "FAIL")
  expect_identical(pb$celltype_qc$reason, "exploratory_not_enabled")
  pb <- matrix_fixture(f$counts, f$md, include_exploratory = TRUE)
  expect_identical(pb$design_audit$audit_status, "EXPLORATORY")
  fit <- fit_interaction(pb, method = "edgeR", verbose = FALSE)
  expect_true(all(get_effects(fit)[[1]]$model_status == "EXPLORATORY"))
})

test_that("missing groups, duplicate samples, repeated subjects and pairs stop inference", {
  f <- matrix_input_fixture()
  expect_identical(audit_fixture(f$md[-(1:3), ])$audit_status, "STOP")
  expect_identical(audit_fixture(f$md[FALSE, ])$audit_status, "STOP")
  md <- f$md; md$sample_id[2] <- md$sample_id[1]
  expect_match(audit_fixture(md)$audit$reason, "unique_sample_ids")
  expect_error(matrix_fixture(f$counts, md), "unique and nonempty")
  md <- f$md; md$subject_id[2] <- md$subject_id[1]
  expect_match(audit_fixture(md)$audit$reason, "independent_subject_id")
  md <- f$md; md$pair_id <- rep(1:6, 2)
  expect_match(audit_fixture(md)$audit$reason, "independent_pair_id")
  md <- f$md; md$shared_control <- seq_len(nrow(md)) == 1L
  expect_match(audit_fixture(md)$audit$reason, "shared_control")
  md <- f$md; md$repeated_measure <- TRUE
  expect_match(audit_fixture(md)$audit$reason, "repeated_measure")
})

test_that("confounding and unsupported multi-batch models cannot be silently ignored", {
  f <- matrix_input_fixture()
  md <- f$md; md$batch_id <- paste(md$factor_A, md$factor_B)
  a <- audit_fixture(md)
  expect_identical(a$audit_status, "STOP")
  expect_true(any(get_qc(a)$observed == "batch_condition_confounded"))
  md$batch_id <- rep(c("batch1", "batch2", "batch1"), 4)
  a <- audit_fixture(md)
  expect_identical(a$audit_status, "STOP")
  expect_true(any(get_qc(a)$observed == "batch_adjustment_unsupported"))
  md$batch_id <- "one_batch"
  expect_identical(audit_fixture(md)$audit_status, "PASS")
  md$batch_id[1] <- NA_character_
  expect_identical(audit_fixture(md)$audit_status, "STOP")
})

test_that("missing cell counts are unassessed and malformed counts/metadata fail early", {
  f <- matrix_input_fixture()
  md <- f$md; md$n_cells <- NULL
  a <- audit_fixture(md)
  expect_identical(a$audit_status, "PASS")
  expect_identical(a$audit$cell_count_qc, "not_assessed")
  for (bad in list(NA_real_, Inf, -1, 1.25)) {
    counts <- f$counts; counts[1, 1] <- bad
    expect_error(matrix_fixture(counts, f$md), "finite, nonnegative raw integer")
  }
  expect_error(matrix_fixture(f$counts[, -1], f$md), "match exactly")
  counts <- f$counts; rownames(counts)[2] <- rownames(counts)[1]
  expect_error(matrix_fixture(counts, f$md), "unique, nonempty")
  counts <- f$counts; counts[, 1] <- 0
  expect_error(matrix_fixture(counts, f$md), "positive count library")
  md <- f$md; md$factor_A[1] <- 2
  expect_error(audit_fixture(md), "only 0/1")
  md <- f$md; md$ConditionA <- !as.logical(md$factor_A)
  expect_error(audit_fixture(md), "conflicts")
  md <- f$md; md$n_cells[1] <- NA_real_
  expect_error(audit_fixture(md), "integer cell counts")
})

test_that("matrix order is respected and per-cell-type admission is independent", {
  f <- matrix_input_fixture()
  md2 <- f$md; md2$n_cells[1:2] <- 0L
  counts <- Matrix::Matrix(f$counts, sparse = TRUE)
  pb <- matrix_fixture(list(A = counts, B = counts),
    list(A = f$md[nrow(f$md):1, ], B = md2))
  expect_identical(pb$status, "PARTIAL")
  expect_identical(names(get_counts(pb)), "A")
  expect_identical(colnames(pb$counts$A), f$md$sample_id)
  expect_identical(pb$celltype_sample_data$A$sample, f$md$sample_id)
  expect_identical(as.matrix(pb$counts$A), f$counts)
  md2 <- f$md; md2$factor_A <- 1L - md2$factor_A
  expect_error(matrix_fixture(list(A = counts, B = counts), list(A = f$md, B = md2)), "conflict across")
})

test_that("public matrix fitting agrees with direct edgeR on the same input", {
  f <- matrix_input_fixture()
  pb <- matrix_fixture(f$counts, f$md, celltype = "Macrophage")
  result <- fit_interaction(pb, method = "edgeR", verbose = FALSE)
  tab <- get_effects(result)$Macrophage
  md <- pb$celltype_sample_data$Macrophage
  design <- stats::model.matrix(~ ConditionA * ConditionB, md)
  y <- edgeR::DGEList(f$counts)
  keep <- edgeR::filterByExpr(y, design = design) & rowSums(y$counts) >= 10
  y <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = FALSE])
  y <- edgeR::estimateDisp(y, design, robust = TRUE)
  fit <- edgeR::glmQLFit(y, design, robust = TRUE)
  direct <- edgeR::glmQLFTest(fit, coef = 4)$table
  expect_equal(tab$gene, rownames(direct))
  expect_equal(tab$log2_fold_change, direct$logFC, tolerance = 1e-10)
  expect_equal(tab$p_value, direct$PValue, tolerance = 1e-10)
  expect_equal(tab$fdr, stats::p.adjust(direct$PValue, "BH"), tolerance = 1e-10)
  expect_true(all(tab$model_status == "PASS"))
  expect_equal(log2(tab$adjusted_mean_combination * tab$adjusted_mean_control /
    (tab$adjusted_mean_icb * tab$adjusted_mean_partner)), tab$log2_fold_change, tolerance = 1e-8)
})

test_that("small matrix DESeq2 fits retain native Wald precision and verifiable legacy provenance", {
  skip_if_not_installed("DESeq2")
  f <- matrix_input_fixture()
  pb <- matrix_fixture(f$counts, f$md, celltype = "Macrophage")
  result <- fit_interaction(pb, method = "DESeq2", verbose = FALSE)
  expect_equal(nrow(result$failures), 0L)
  fit <- result$celltype_results$Macrophage
  expect_s4_class(fit$transform, "DESeqTransform")
  native <- as.data.frame(DESeq2::results(fit$model, name = fit$coefficient_names[["interaction"]]))
  tab <- fit$effects$interaction
  expect_equal(tab$gene, rownames(native))
  expect_equal(tab$log2_fold_change, native$log2FoldChange)
  expect_equal(tab$standard_error, native$lfcSE)
  expect_equal(tab$statistic, native$stat)
  expect_true(all(tab$precision_source == "DESeq2_Wald_lfcSE"))
  fit$effects$interaction$precision_source <- NULL
  fit$effects$interaction$effect_source <- NULL
  expect_equal(scFactorial:::.scf_gene_meta_table(fit, "legacy", "Macrophage"), fit$effects$interaction)
  fit$effects$interaction$log2_fold_change <- tab$log2_fold_change / 2
  expect_error(scFactorial:::.scf_gene_meta_table(fit, "legacy", "Macrophage"), "differs from the native")
})

test_that("sample audits persist using the common result API", {
  f <- matrix_input_fixture()
  a <- audit_fixture(f$md)
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path))
  save_scfactorial(a, path)
  b <- read_scfactorial(path)
  expect_identical(as.data.frame(b), a$audit)
  expect_output(print(b), "SampleDesignAudit")
})
