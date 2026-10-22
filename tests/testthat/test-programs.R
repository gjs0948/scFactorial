program_fixture <- function(n_programs = 3L) {
  samples <- paste0("s", 1:12)
  condition <- rep(c("Control", "ConditionA", "ConditionB", "Combination"), each = 3)
  md <- data.frame(sample = samples, condition = condition,
    ConditionA = condition %in% c("ConditionA", "Combination"),
    ConditionB = condition %in% c("ConditionB", "Combination"))
  genes <- paste0("g", 1:30)
  expr <- matrix(rnorm(30 * 12), 30, dimnames = list(genes, samples))
  sets <- setNames(lapply(seq_len(n_programs), function(i) genes[((i - 1) * 6 + 1):(i * 6)]), paste0("p", seq_len(n_programs)))
  list(expr = list(T = expr), md = list(T = md), sets = sets)
}

test_that("logCPM scoring preserves expression and stable dimensions", {
  f <- program_fixture()
  z <- score_programs(f$expr, f$sets, f$md, input_type = "logCPM", method = "GSVA", verbose = FALSE)
  expect_s3_class(z, "ProgramScore")
  expect_equal(z$expression$T, f$expr$T)
  expect_identical(colnames(z$raw_scores$T), f$md$T$sample)
  expect_identical(rownames(z$raw_scores$T), names(f$sets))
  expect_true(all(z$coverage$status == "PASS"))
})

test_that("program interaction contrast has the four-group sign", {
  f <- program_fixture()
  raw <- rbind(p1 = rep(c(0, 0, 0, 2), each = 3), p2 = rep(c(0, 1, 1, 2), each = 3))
  colnames(raw) <- f$md$T$sample
  score <- scFactorial:::.new_program_score(list(), list(T = raw), list(T = raw),
    data.frame(celltype = rep("T", 2), program_id = c("p1", "p2"), original_size = 5L,
      matched_size = 5L, coverage = 1, status = "PASS"), data.frame(), f$md,
    "GSVA", data.frame())
  fit <- fit_program_interaction(score, inference_scale = "raw", min_programs_ebayes = 3L, verbose = FALSE)
  tab <- get_program_effects(fit)
  expect_equal(tab$effect[match("p1", tab$program_id)], 2, tolerance = 1e-10)
  expect_equal(tab$effect[match("p2", tab$program_id)], 0, tolerance = 1e-10)
  expect_true(all(tab$engine == "lm"))
})

test_that("program meta keeps exact strata separate", {
  f <- program_fixture()
  make_result <- function(effect, method = "GSVA") scFactorial:::.new_program_interaction(
    method, "z", list(T = list()),
    data.frame(celltype = "T", program_id = "p1", effect = effect, standard_error = .2,
      statistic = effect / .2, p_value = .1, scoring_method = method, inference_scale = "z", fdr = .1, engine = "lm"),
    data.frame(), list(), list())
  studies <- list(a = make_result(.8), b = make_result(1), c = make_result(1.2))
  meta <- meta_program_interaction(studies, verbose = FALSE)
  expect_length(meta$leave_one_out, 0L)
  expect_s3_class(meta, "ProgramMetaResult")
  expect_equal(nrow(get_program_meta(meta)), 1L)
  expect_equal(meta$results$n_studies, 3L)
  direct <- metafor::rma.uni(yi = c(.8, 1, 1.2), sei = rep(.2, 3), method = "REML", test = "knha")
  expect_equal(meta$results$effect, as.numeric(direct$b), tolerance = 1e-10)
  expect_equal(meta$results$standard_error, direct$se, tolerance = 1e-10)
  mixed <- studies
  mixed$c$effects$inference_scale <- "raw"
  mixed$c$inference_scale <- "raw"
  expect_equal(nrow(meta_program_interaction(mixed, verbose = FALSE)$results), 0L)
  expect_error(meta_program_interaction(studies, min_studies = 2L, verbose = FALSE), "greater than or equal to 3")
  expect_error(meta_program_interaction(setNames(studies, c("a", "a", "c")), verbose = FALSE), "uniquely named")
  empty <- studies
  empty$a$effects <- empty$a$effects[FALSE, ]
  empty$a$celltype_results <- list()
  expect_equal(nrow(meta_program_interaction(empty, verbose = FALSE)$results), 0L)
  empty$b <- empty$c <- empty$a
  expect_equal(nrow(meta_program_interaction(empty, verbose = FALSE)$results), 0L)
})
