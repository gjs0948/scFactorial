#' Fit factorial interaction models
#'
#' @param pseudobulk A PseudoBulk object.
#' @param method Modeling method. Version 0.1 supports `DESeq2`.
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
  if (!identical(method, "DESeq2")) {
    .scf_stop("Version 0.1 supports only `method = \"DESeq2\"`.")
  }
  if (pseudobulk$status == "FAIL") {
    .scf_stop("Cannot fit interaction models for a FAIL PseudoBulk object.")
  }
  if (min_count < 0 || alpha <= 0 || alpha >= 1) {
    .scf_stop("`min_count` must be non-negative and `alpha` must be in (0, 1).")
  }
  .scf_require_namespace("DESeq2")

  results <- list()
  failures <- list()
  for (celltype in names(pseudobulk$counts)) {
    if (verbose) message("Fitting interaction model: ", celltype)
    fit <- tryCatch(
      .scf_fit_deseq2(
        pseudobulk$counts[[celltype]],
        pseudobulk$sample_data,
        min_count,
        alpha,
        verbose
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
    provenance = .scf_new_provenance(match.call())
  )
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
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = round(counts),
    colData = coldata,
    design = ~ ConditionA * ConditionB
  )
  keep <- rowSums(DESeq2::counts(dds)) >= min_count
  if (!any(keep)) {
    .scf_stop("No genes remain after applying `min_count`.")
  }
  dds <- DESeq2::DESeq(dds[keep, ], quiet = !verbose)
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
  list(
    model = dds,
    transform = DESeq2::vst(dds, blind = FALSE),
    coefficient_names = coefficients,
    effects = effects
  )
}

.scf_standardize_deseq_result <- function(result) {
  table <- as.data.frame(result)
  data.frame(
    gene = rownames(table),
    base_mean = table$baseMean,
    log2_fold_change = table$log2FoldChange,
    standard_error = table$lfcSE,
    statistic = table$stat,
    p_value = table$pvalue,
    fdr = table$padj,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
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
