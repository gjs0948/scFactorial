#' Fit factorial interaction models
#'
#' @param pseudobulk A PseudoBulk object.
#' @param method Modeling method: `DESeq2` or edgeR quasi-likelihood GLM.
#' @param min_count Minimum total count across samples for gene filtering.
#' @param alpha Significance level passed to DESeq2 result extraction.
#' @param verbose Emit progress messages.
#'
#' @return An InteractionResult object.
#' @export
fit_interaction <- function(
    pseudobulk,
    method = "DESeq2",
    min_count = 10L,
    alpha = 0.05,
    verbose = TRUE) {
  validate_pseudobulk(pseudobulk)
  .scf_assert_scalar(method, "method", "character")
  .scf_assert_scalar(min_count, "min_count", "numeric")
  .scf_assert_scalar(alpha, "alpha", "numeric")
  .scf_assert_scalar(verbose, "verbose", "logical")
  if (!method %in% c("DESeq2", "edgeR")) {
    .scf_stop("`method` must be `\"DESeq2\"` or `\"edgeR\"`.")
  }
  if (pseudobulk$status == "FAIL") {
    .scf_stop("Cannot fit interaction models for a FAIL PseudoBulk object.")
  }
  if (min_count < 0 || alpha <= 0 || alpha >= 1) {
    .scf_stop("`min_count` must be non-negative and `alpha` must be in (0, 1).")
  }
  .scf_require_namespace(method)

  results <- list()
  failures <- list()
  for (celltype in names(pseudobulk$counts)) {
    if (verbose) message("Fitting interaction model: ", celltype)
    fit <- tryCatch(
      if (identical(method, "DESeq2")) .scf_fit_deseq2(
        pseudobulk$counts[[celltype]],
        pseudobulk$celltype_sample_data[[celltype]],
        min_count,
        alpha,
        verbose
      ) else .scf_fit_edger(
        pseudobulk$counts[[celltype]], pseudobulk$celltype_sample_data[[celltype]],
        min_count, verbose
      ),
      error = function(error) error
    )
    if (inherits(fit, "error")) {
      failures[[celltype]] <- data.frame(
        celltype = celltype,
        stage = "interaction",
        error = conditionMessage(fit),
        stringsAsFactors = FALSE
      )
      if (verbose) message("Interaction failed for ", celltype, ": ", conditionMessage(fit))
    } else {
      if (!is.null(pseudobulk$design_audit)) {
        audit <- pseudobulk$design_audit
        status <- audit$audit_status[match(celltype, audit$celltype)]
        fit$effects <- lapply(fit$effects, function(table) {
          table$model_status <- status
          table
        })
      }
      results[[celltype]] <- fit
    }
  }
  .new_interaction_result(
    method = method,
    design_formula = ~ ConditionA * ConditionB,
    sample_data = pseudobulk$sample_data,
    celltype_results = results,
    failures = if (length(failures) > 0L) .scf_bind_rows(failures) else .scf_empty_failures(),
    pseudobulk_qc = pseudobulk$celltype_qc,
    parameters = list(method = method, min_count = as.integer(min_count), alpha = alpha),
    provenance = .scf_new_provenance(match.call()),
    messages = pseudobulk$messages
  )
}

.scf_fit_edger <- function(counts, sample_data, min_count, verbose) {
  if (anyNA(counts) || any(counts < 0)) .scf_stop("Count matrices must contain non-missing, non-negative values.")
  if (!setequal(colnames(counts), sample_data$sample)) .scf_stop("Count matrix and sample metadata contain different samples.")
  coldata <- as.data.frame(sample_data, stringsAsFactors = FALSE)
  coldata <- coldata[match(colnames(counts), coldata$sample), , drop = FALSE]
  coldata$ConditionA <- factor(as.logical(coldata$ConditionA), levels = c(FALSE, TRUE))
  coldata$ConditionB <- factor(as.logical(coldata$ConditionB), levels = c(FALSE, TRUE))
  rownames(coldata) <- coldata$sample
  design <- stats::model.matrix(~ ConditionA * ConditionB, coldata)
  if (qr(design)$rank < ncol(design)) .scf_stop("The ConditionA-by-ConditionB design matrix is not full rank.")
  y <- edgeR::DGEList(counts = round(counts), samples = coldata)
  keep_expr <- edgeR::filterByExpr(y, design = design)
  keep_count <- rowSums(y$counts) >= min_count
  keep <- keep_expr & keep_count
  if (!any(keep)) .scf_stop("No genes remain after applying edgeR filtering and `min_count`.")
  y <- y[keep, , keep.lib.sizes = FALSE]
  y <- edgeR::calcNormFactors(y)
  y <- edgeR::estimateDisp(y, design, robust = TRUE)
  fit <- edgeR::glmQLFit(y, design, robust = TRUE)
  coefficients <- c(main_a = "ConditionATRUE", main_b = "ConditionBTRUE", interaction = "ConditionATRUE:ConditionBTRUE")
  missing <- setdiff(coefficients, colnames(design))
  if (length(missing) > 0L) .scf_stop("Expected edgeR coefficient(s) missing: ", paste(missing, collapse = ", "))
  effects <- lapply(coefficients, function(coefficient) .scf_standardize_edger_result(
    edgeR::glmQLFTest(fit, coef = coefficient), y, test_df = 1L
  ))
  adjusted_means <- .scf_edger_adjusted_means(fit, rownames(y), reference_library_size = 1e6)
  effects <- lapply(effects, .scf_append_adjusted_means, adjusted_means = adjusted_means)
  list(model = fit, transform = edgeR::cpm(y, log = TRUE, prior.count = 2),
    coefficient_names = coefficients, effects = effects,
    adjusted_means = adjusted_means,
    normalization = data.frame(sample = colnames(y),
      library_size = y$samples$lib.size,
      norm_factor = y$samples$norm.factors,
      effective_library_size = y$samples$lib.size * y$samples$norm.factors,
      stringsAsFactors = FALSE))
}

.scf_standardize_edger_result <- function(result, y, test_df = 1L) {
  .scf_assert_scalar(test_df, "test_df", "numeric")
  if (test_df < 1 || test_df %% 1 != 0) {
    .scf_stop("`test_df` must be a positive integer.")
  }
  table <- result$table
  p <- table$PValue
  denominator_df <- result$df.total
  if (length(denominator_df) == 1L) denominator_df <- rep(denominator_df, nrow(table))
  # edgeR's quasi-likelihood F test does not expose a coefficient-level
  # standard error for this contrast.  Do not reverse-engineer one from
  # |logFC|/sqrt(F): that quantity is not a valid precision estimate for
  # reporting or cross-study meta-analysis.
  standard_error <- rep(NA_real_, nrow(table))
  data.frame(gene = rownames(table), base_mean = rowMeans(y$counts),
    log2_fold_change = table$logFC,
    standard_error = standard_error,
    ci_lower = NA_real_,
    ci_upper = NA_real_,
    statistic = table$F, test_df = as.integer(test_df),
    denominator_df = as.numeric(denominator_df),
    statistic_type = "quasi_likelihood_F",
    precision_source = "not_available_edgeR_QL",
    p_value = p, fdr = stats::p.adjust(p, method = "BH"),
    stringsAsFactors = FALSE, row.names = NULL)
}

.scf_fit_deseq2 <- function(counts, sample_data, min_count, alpha, verbose) {
  if (anyNA(counts) || any(counts < 0)) {
    .scf_stop("Count matrices must contain non-missing, non-negative values.")
  }
  if (!setequal(colnames(counts), sample_data$sample)) {
    .scf_stop("Count matrix and sample metadata contain different samples.")
  }
  coldata <- as.data.frame(sample_data, stringsAsFactors = FALSE)
  coldata <- coldata[match(colnames(counts), coldata$sample), , drop = FALSE]
  coldata$ConditionA <- factor(as.logical(coldata$ConditionA), levels = c(FALSE, TRUE))
  coldata$ConditionB <- factor(as.logical(coldata$ConditionB), levels = c(FALSE, TRUE))
  rownames(coldata) <- coldata$sample
  design_matrix <- stats::model.matrix(~ ConditionA * ConditionB, coldata)
  if (qr(design_matrix)$rank < ncol(design_matrix)) {
    .scf_stop("The ConditionA-by-ConditionB design matrix is not full rank.")
  }
  filter_y <- edgeR::DGEList(counts = round(counts))
  keep_expr <- edgeR::filterByExpr(filter_y, design = design_matrix)
  keep_count <- rowSums(filter_y$counts) >= min_count
  keep <- keep_expr & keep_count
  if (!any(keep)) {
    .scf_stop("No genes remain after applying edgeR `filterByExpr` and `min_count`.")
  }
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = round(counts[keep, , drop = FALSE]),
    colData = coldata,
    design = ~ ConditionA * ConditionB
  )
  dds <- DESeq2::DESeq(dds, quiet = !verbose)
  available <- DESeq2::resultsNames(dds)
  coefficients <- c(
    main_a = "ConditionA_TRUE_vs_FALSE",
    main_b = "ConditionB_TRUE_vs_FALSE",
    interaction = "ConditionATRUE.ConditionBTRUE"
  )
  missing <- setdiff(coefficients, available)
  if (length(missing) > 0L) {
    .scf_stop(
      "Expected DESeq2 coefficient(s) missing: ", paste(missing, collapse = ", "),
      ". Available: ", paste(available, collapse = ", "), "."
    )
  }
  effects <- lapply(coefficients, function(coefficient) {
    .scf_standardize_deseq_result(
      DESeq2::results(dds, name = coefficient, alpha = alpha)
    )
  })
  adjusted_means <- .scf_deseq2_adjusted_means(dds)
  effects <- lapply(effects, .scf_append_adjusted_means, adjusted_means = adjusted_means)
  # The fast vst() helper requires 1,000 genes with normalized mean > 5.
  # Small public matrix inputs still have valid Wald fits and use the full VST.
  enough_for_fast_vst <- sum(rowMeans(DESeq2::counts(dds, normalized = TRUE)) > 5) >= 1000L
  transformed <- if (enough_for_fast_vst) {
    DESeq2::vst(dds, blind = FALSE)
  } else {
    DESeq2::varianceStabilizingTransformation(dds, blind = FALSE)
  }
  list(
    model = dds,
    transform = transformed,
    coefficient_names = coefficients,
    effects = effects,
    adjusted_means = adjusted_means,
    normalization = data.frame(sample = colnames(dds),
      size_factor = DESeq2::sizeFactors(dds), stringsAsFactors = FALSE)
  )
}

.scf_standardize_deseq_result <- function(result) {
  table <- as.data.frame(result)
  data.frame(
    gene = rownames(table),
    base_mean = table$baseMean,
    log2_fold_change = table$log2FoldChange,
    standard_error = table$lfcSE,
    ci_lower = table$log2FoldChange - stats::qnorm(0.975) * table$lfcSE,
    ci_upper = table$log2FoldChange + stats::qnorm(0.975) * table$lfcSE,
    statistic = table$stat,
    test_df = 1L,
    statistic_type = "wald_z",
    precision_source = "DESeq2_Wald_lfcSE",
    effect_source = "DESeq2_results_unshrunk",
    p_value = table$pvalue,
    fdr = table$padj,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

.scf_factorial_prediction_design <- function() {
  data.frame(
    adjusted_mean_control = c(1, 0, 0, 0),
    adjusted_mean_icb = c(1, 1, 0, 0),
    adjusted_mean_partner = c(1, 0, 1, 0),
    adjusted_mean_combination = c(1, 1, 1, 1),
    row.names = c("(Intercept)", "ConditionATRUE", "ConditionBTRUE",
      "ConditionATRUE:ConditionBTRUE"), check.names = FALSE)
}

.scf_edger_adjusted_means <- function(fit, genes, reference_library_size = 1e6) {
  prediction_design <- t(.scf_factorial_prediction_design())
  coefficient_names <- rownames(.scf_factorial_prediction_design())
  if (!all(coefficient_names %in% colnames(fit$coefficients))) {
    .scf_stop("edgeR fit is missing factorial coefficients needed for adjusted means.")
  }
  linear_predictor <- fit$coefficients[, coefficient_names, drop = FALSE] %*%
    t(prediction_design)
  means <- exp(linear_predictor) * reference_library_size
  means <- as.data.frame(means, stringsAsFactors = FALSE)
  names(means) <- rownames(prediction_design)
  means$gene <- genes
  means$reference_library_size <- reference_library_size
  means[c("gene", rownames(prediction_design), "reference_library_size")]
}

.scf_deseq2_adjusted_means <- function(dds) {
  coefficients <- stats::coef(dds)
  expected <- c("Intercept", "ConditionA_TRUE_vs_FALSE", "ConditionB_TRUE_vs_FALSE",
    "ConditionATRUE.ConditionBTRUE")
  if (!all(expected %in% colnames(coefficients))) {
    .scf_stop("DESeq2 fit is missing factorial coefficients needed for adjusted means.")
  }
  prediction_design <- t(.scf_factorial_prediction_design())
  linear_predictor <- coefficients[, expected, drop = FALSE] %*% t(prediction_design)
  means <- as.data.frame(2^linear_predictor, stringsAsFactors = FALSE)
  names(means) <- rownames(prediction_design)
  means$gene <- rownames(coefficients)
  means$reference_size_factor <- 1
  means[c("gene", rownames(prediction_design), "reference_size_factor")]
}

.scf_append_adjusted_means <- function(table, adjusted_means) {
  adjusted_means <- adjusted_means[match(table$gene, adjusted_means$gene), , drop = FALSE]
  cbind(table, adjusted_means[setdiff(names(adjusted_means), "gene")])
}

# Internal compatibility helper for legacy DESeq2-style result tables.
annotate_interaction_deg <- function(result_table, padj_cutoff = 0.05, lfc_cutoff = 1) {
  .scf_assert_columns(result_table, c("log2FoldChange", "padj"), "result_table")
  significant <- !is.na(result_table$padj) &
    result_table$padj < padj_cutoff &
    abs(result_table$log2FoldChange) > lfc_cutoff
  result_table$significant <- significant
  result_table$direction <- ifelse(
    significant & result_table$log2FoldChange > 0,
    "Up",
    ifelse(significant & result_table$log2FoldChange < 0, "Down", "NS")
  )
  result_table
}
