abundance_fixture <- function(effect = 0.10, zero = FALSE) {
  condition <- rep(c("Control", "ICB", "Partner", "Combination"), each = 4L)
  p <- rep(c(0.20, 0.25, 0.30, 0.25 + effect), each = 4L) +
    rep(c(-0.006, -0.002, 0.002, 0.006), 4L)
  total <- rep(1000L, 16L)
  focal <- round(p * total)
  if (zero) focal[c(1L, 5L)] <- 0L
  counts <- rbind(Focal = focal, Other = total - focal)
  colnames(counts) <- paste0("s", seq_len(ncol(counts)))
  sample_data <- data.frame(
    sample = colnames(counts), condition = condition,
    ConditionA = condition %in% c("ICB", "Combination"),
    ConditionB = condition %in% c("Partner", "Combination"),
    subject = paste0("mouse", seq_len(ncol(counts))),
    study_id = "simulation", analysis_level = "major",
    denominator_scope = "test", stringsAsFactors = FALSE)
  list(counts = counts, sample_data = sample_data)
}

testthat::test_that("factorial interaction has the manual transformed-scale sign", {
  positive <- abundance_fixture(0.20)
  null <- abundance_fixture(0.00)
  null$counts["Focal", ] <- rep(c(244L, 248L, 252L, 256L), 4L)
  null$counts["Other", ] <- 1000L - null$counts["Focal", ]
  negative <- abundance_fixture(-0.05)
  fit <- function(z) fit_abundance_interaction(z$counts, z$sample_data,
    subject_col = "subject", min_total_celltype_cells = 1L, verbose = FALSE)
  pfit <- fit(positive); zfit <- fit(null); nfit <- fit(negative)
  testthat::expect_gt(pfit$effects$interaction_effect[pfit$effects$cell_type == "Focal"], 0)
  testthat::expect_lt(nfit$effects$interaction_effect[nfit$effects$cell_type == "Focal"], 0)
  testthat::expect_lt(abs(zfit$effects$interaction_effect[zfit$effects$cell_type == "Focal"]), 1e-3)
  transformed <- pfit$sample_proportions
  transformed <- transformed[transformed$cell_type == "Focal", ]
  means <- tapply(transformed$asin_proportion, transformed$condition, mean)
  manual <- means["Combination"] - means["ICB"] - means["Partner"] + means["Control"]
  testthat::expect_equal(pfit$effects$interaction_effect[pfit$effects$cell_type == "Focal"], unname(manual), tolerance = 1e-12)
})

testthat::test_that("sample order and explicit zero proportions are safe", {
  fixture <- abundance_fixture(0.20, zero = TRUE)
  first <- fit_abundance_interaction(fixture$counts, fixture$sample_data,
    subject_col = "subject", min_total_celltype_cells = 1L, verbose = FALSE)
  order <- sample(seq_len(ncol(fixture$counts)))
  second <- fit_abundance_interaction(fixture$counts[, order], fixture$sample_data,
    subject_col = "subject", min_total_celltype_cells = 1L, verbose = FALSE)
  testthat::expect_equal(first$effects$interaction_effect, second$effects$interaction_effect, tolerance = 1e-12)
  zero_rows <- first$sample_proportions$cell_type == "Focal" & first$sample_proportions$cell_count == 0
  testthat::expect_true(all(first$sample_proportions$asin_proportion[zero_rows] == 0))
  expected_logit <- log(((0 + 0.5) / (1000 + 0.5 * 2)) /
    (1 - ((0 + 0.5) / (1000 + 0.5 * 2))))
  testthat::expect_equal(first$sample_proportions$logit_proportion[zero_rows],
    rep(expected_logit, sum(zero_rows)), tolerance = 1e-12)
})

testthat::test_that("STOP conditions suppress inference", {
  fixture <- abundance_fixture(0.20)
  fixture$sample_data$independence_status <- "Assumed independent; verify against publication"
  stopped <- fit_abundance_interaction(fixture$counts, fixture$sample_data,
    subject_col = "subject", min_total_celltype_cells = 1L, verbose = FALSE)
  testthat::expect_true(all(stopped$effects$model_status == "STOP"))
  testthat::expect_true(all(is.na(stopped$effects$P_value)))
  repeated <- abundance_fixture(0.20)
  repeated$sample_data$subject[2L] <- repeated$sample_data$subject[1L]
  stopped2 <- fit_abundance_interaction(repeated$counts, repeated$sample_data,
    subject_col = "subject", min_total_celltype_cells = 1L, verbose = FALSE)
  testthat::expect_true(all(stopped2$effects$model_status == "STOP"))
  testthat::expect_match(stopped2$effects$diagnostic_message[1L], "repeated_subject")
})

testthat::test_that("batch confounding and low prevalence STOP", {
  fixture <- abundance_fixture(0.20)
  fixture$sample_data$batch <- fixture$sample_data$condition
  stopped <- fit_abundance_interaction(fixture$counts, fixture$sample_data,
    subject_col = "subject", batch_col = "batch",
    min_total_celltype_cells = 1L, verbose = FALSE)
  testthat::expect_true(all(stopped$effects$model_status == "STOP"))
  sparse <- abundance_fixture(0.20)
  sparse$counts["Focal", sparse$sample_data$condition == "ICB"] <- c(1L, 0L, 0L, 0L)
  sparse$counts["Other", ] <- 1000L - sparse$counts["Focal", ]
  stopped2 <- fit_abundance_interaction(sparse$counts, sparse$sample_data,
    subject_col = "subject", min_total_celltype_cells = 1L, verbose = FALSE)
  focal <- stopped2$effects[stopped2$effects$cell_type == "Focal", ]
  testthat::expect_identical(focal$model_status, "STOP")
  testthat::expect_true(is.na(focal$P_value))
})

testthat::test_that("result methods and denominator identities work", {
  fixture <- abundance_fixture(0.20)
  fit <- fit_abundance_interaction(fixture$counts, fixture$sample_data,
    subject_col = "subject", min_total_celltype_cells = 1L, verbose = FALSE)
  testthat::expect_s3_class(fit, "AbundanceInteractionResult")
  testthat::expect_identical(as.data.frame(fit), get_abundance_effects(fit))
  sums <- tapply(fit$sample_proportions$cell_count, fit$sample_proportions$sample, sum)
  testthat::expect_equal(as.numeric(sums[fixture$sample_data$sample]), as.numeric(colSums(fixture$counts)))
  path <- tempfile(fileext = ".rds"); on.exit(unlink(path), add = TRUE)
  save_scfactorial(fit, path)
  testthat::expect_s3_class(read_scfactorial(path), "AbundanceInteractionResult")
})

testthat::test_that("factorial inference agrees with official propeller entry point", {
  fixture <- abundance_fixture(0.20)
  fixture$counts <- rbind(fixture$counts["Focal", , drop = FALSE],
    OtherA = floor(fixture$counts["Other", ] / 2),
    OtherB = ceiling(fixture$counts["Other", ] / 2))
  fit <- fit_abundance_interaction(fixture$counts, fixture$sample_data,
    subject_col = "subject", min_total_celltype_cells = 1L, robust = TRUE,
    verbose = FALSE)
  prepared <- scFactorial:::.scf_prepare_abundance_samples(fixture$sample_data, fixture$counts)
  prop <- suppressMessages(scFactorial:::.scf_speckle_transform(fixture$counts, "asin"))
  design <- scFactorial:::.scf_abundance_design(prepared, NULL)
  official <- suppressMessages(speckle::propeller.ttest(prop.list = prop,
    design = design$design, contrasts = design$contrast, robust = TRUE,
    trend = FALSE, sort = FALSE))
  testthat::expect_equal(fit$effects$P_value,
    official[fit$effects$cell_type, "P.Value"], tolerance = 1e-12)
})
