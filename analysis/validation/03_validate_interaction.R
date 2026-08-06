#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
study <- if (length(args) >= 1L) args[[1L]] else stop("Usage: Rscript analysis/validation/03_validate_interaction.R <study>", call. = FALSE)

source("analysis/validation/helpers.R")
output_dir <- validation_output_dir(study, "interaction")
pseudobulk <- load_validation_artifact(study, "pseudobulk")
min_count <- as.integer(Sys.getenv("SCFACTORIAL_MIN_COUNT", unset = "10"))
alpha <- as.numeric(Sys.getenv("SCFACTORIAL_ALPHA", unset = "0.05"))

interaction <- scFactorial::fit_interaction(
  pseudobulk,
  min_count = min_count,
  alpha = alpha,
  verbose = FALSE
)
if (length(interaction$successful_celltypes) == 0L) {
  stop("No cell type produced a successful interaction model.", call. = FALSE)
}

celltype <- interaction$successful_celltypes[[1L]]
fit <- interaction$celltype_results[[celltype]]
direct <- scFactorial:::.scf_standardize_deseq_result(DESeq2::results(
  fit$model,
  name = fit$coefficient_names[["interaction"]],
  alpha = alpha
))
observed <- fit$effects$interaction
effect_columns <- c(
  "gene", "base_mean", "log2_fold_change", "standard_error",
  "statistic", "p_value", "fdr"
)
valid_probability <- function(x) all(is.na(x) | (is.finite(x) & x >= 0 & x <= 1))
design_matrix <- stats::model.matrix(~ ConditionA * ConditionB, interaction$sample_data)

checks <- data.frame(
  check = c(
    "object_status", "fixed_formula", "sample_order", "full_rank",
    "three_effects", "effect_schema", "probability_ranges",
    "coefficient_names", "direct_deseq2_interaction"
  ),
  passed = c(
    interaction$status %in% c("PASS", "PARTIAL"),
    identical(deparse(interaction$design_formula), "~ConditionA * ConditionB"),
    identical(interaction$sample_data$sample, colnames(pseudobulk$counts[[celltype]])),
    qr(design_matrix)$rank == ncol(design_matrix),
    all(vapply(interaction$celltype_results, function(x) identical(sort(names(x$effects)), sort(c("main_a", "main_b", "interaction"))), logical(1))),
    all(vapply(interaction$celltype_results, function(x) all(vapply(x$effects, function(y) identical(names(y), effect_columns), logical(1))), logical(1))),
    all(vapply(interaction$celltype_results, function(x) all(vapply(x$effects, function(y) valid_probability(y$p_value) && valid_probability(y$fdr), logical(1))), logical(1))),
    identical(unname(fit$coefficient_names), c("ConditionA_TRUE_vs_FALSE", "ConditionB_TRUE_vs_FALSE", "ConditionATRUE.ConditionBTRUE")),
    isTRUE(all.equal(observed, direct, tolerance = 1e-12, check.attributes = TRUE))
  ),
  stringsAsFactors = FALSE
)
summary <- data.frame(
  study = study,
  status = interaction$status,
  successful_celltypes = length(interaction$successful_celltypes),
  failed_celltypes = nrow(interaction$failures),
  checked_celltype = celltype,
  tested_genes = nrow(observed),
  stringsAsFactors = FALSE
)

write_validation_artifacts(output_dir, "interaction", interaction, summary)
write_validation_checks(output_dir, "interaction", checks)
message("Interaction validation passed for ", study, ". Results written to ", output_dir)
