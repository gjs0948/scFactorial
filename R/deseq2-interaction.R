#' Run DESeq2 for a factorial interaction
#'
#' Fits the fixed model `~ ICB * Partner` to one pseudobulk count matrix and
#' returns both main effects and the interaction coefficient.
#'
#' @param counts_mat A genes-by-samples raw count matrix.
#' @param sample_metadata One-row-per-sample metadata produced by
#'   [prepare_factorial_metadata()].
#' @param min_count Minimum total count across samples used for gene filtering.
#' @param alpha Significance level passed to [DESeq2::results()].
#' @param quiet Passed to [DESeq2::DESeq()].
#'
#' @return A list containing the fitted objects, sample metadata, and three
#'   coefficient tables.
#' @export
run_interaction_deseq2 <- function(
    counts_mat,
    sample_metadata,
    min_count = 10,
    alpha = 0.05,
    quiet = TRUE) {
  .scf_require_namespace("DESeq2")
  .scf_assert_scalar(min_count, "min_count", "numeric")
  .scf_assert_scalar(alpha, "alpha", "numeric")
  .scf_assert_scalar(quiet, "quiet", "logical")
  if (min_count < 0 || alpha <= 0 || alpha >= 1) {
    .scf_stop("`min_count` must be non-negative and `alpha` must be in (0, 1).")
  }
  if (!(is.matrix(counts_mat) || inherits(counts_mat, "Matrix"))) {
    .scf_stop("`counts_mat` must be a matrix-like genes-by-samples object.")
  }
  if (is.null(rownames(counts_mat)) || is.null(colnames(counts_mat))) {
    .scf_stop("`counts_mat` must have gene row names and sample column names.")
  }
  if (anyNA(counts_mat) || any(counts_mat < 0)) {
    .scf_stop("`counts_mat` must contain non-missing, non-negative counts.")
  }
  .scf_assert_columns(
    sample_metadata,
    c("sample", "treatment", "ICB", "Partner"),
    "sample_metadata"
  )
  if (anyDuplicated(sample_metadata$sample)) {
    .scf_stop("`sample_metadata$sample` must contain unique sample identifiers.")
  }
  if (!setequal(colnames(counts_mat), sample_metadata$sample)) {
    .scf_stop("Count-matrix columns and sample metadata must contain the same samples.")
  }

  coldata <- as.data.frame(sample_metadata, stringsAsFactors = FALSE)
  coldata <- coldata[match(colnames(counts_mat), coldata$sample), , drop = FALSE]
  coldata$ICB <- factor(
    as.character(coldata$ICB) %in% c("TRUE", "1"),
    levels = c(FALSE, TRUE)
  )
  coldata$Partner <- factor(
    as.character(coldata$Partner) %in% c("TRUE", "1"),
    levels = c(FALSE, TRUE)
  )
  rownames(coldata) <- coldata$sample

  combinations <- unique(coldata[c("ICB", "Partner")])
  if (nrow(combinations) != 4L) {
    .scf_stop("All four ICB-by-Partner treatment combinations are required.")
  }
  design_matrix <- stats::model.matrix(~ ICB * Partner, data = coldata)
  if (qr(design_matrix)$rank < ncol(design_matrix)) {
    .scf_stop("The factorial design matrix is not full rank.")
  }

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = round(counts_mat),
    colData = coldata,
    design = ~ ICB * Partner
  )
  keep <- rowSums(DESeq2::counts(dds)) >= min_count
  if (!any(keep)) {
    .scf_stop("No genes remain after applying `min_count`.")
  }
  dds <- dds[keep, ]
  dds <- DESeq2::DESeq(dds, quiet = quiet)
  coefficient_names <- DESeq2::resultsNames(dds)
  required_coefficients <- c(
    icb = "ICB_TRUE_vs_FALSE",
    partner = "Partner_TRUE_vs_FALSE",
    interaction = "ICBTRUE.PartnerTRUE"
  )
  missing_coefficients <- setdiff(required_coefficients, coefficient_names)
  if (length(missing_coefficients) > 0L) {
    .scf_stop(
      "Expected DESeq2 coefficient(s) not found: ",
      paste(missing_coefficients, collapse = ", "), ". Available: ",
      paste(coefficient_names, collapse = ", "), "."
    )
  }

  message("Fitted DESeq2 interaction model for ", ncol(dds), " samples.")
  list(
    dds = dds,
    vst = DESeq2::vst(dds, blind = FALSE),
    coldata = coldata,
    res_icb = .deseq_result_table(dds, required_coefficients[["icb"]], alpha),
    res_partner = .deseq_result_table(dds, required_coefficients[["partner"]], alpha),
    res_interaction = .deseq_result_table(
      dds,
      required_coefficients[["interaction"]],
      alpha
    )
  )
}

#' Run interaction models for all retained cell types
#'
#' @param pseudobulk Named list of genes-by-samples count matrices.
#' @param sample_metadata Sample metadata shared by the matrices.
#' @param ... Arguments passed to [run_interaction_deseq2()].
#'
#' @return A list containing named successful `results` and a `failures` table.
#' @export
run_celltype_interactions <- function(pseudobulk, sample_metadata, ...) {
  .scf_assert_named_list(pseudobulk, "pseudobulk")
  results <- list()
  failures <- list()

  for (celltype in names(pseudobulk)) {
    message("Running DESeq2 interaction model: ", celltype)
    fit <- tryCatch(
      run_interaction_deseq2(
        counts_mat = pseudobulk[[celltype]],
        sample_metadata = sample_metadata,
        ...
      ),
      error = function(error) error
    )
    if (inherits(fit, "error")) {
      failures[[celltype]] <- data.frame(
        celltype = celltype,
        stage = "DESeq2",
        error = conditionMessage(fit),
        stringsAsFactors = FALSE
      )
      message("DESeq2 failed for ", celltype, ": ", conditionMessage(fit))
    } else {
      results[[celltype]] <- fit
    }
  }
  list(results = results, failures = .scf_bind_rows(failures))
}

#' Annotate interaction differential expression results
#'
#' @param result_table A DESeq2 result table containing `log2FoldChange` and
#'   `padj`.
#' @param padj_cutoff Adjusted P-value cutoff.
#' @param lfc_cutoff Absolute log2-fold-change cutoff.
#'
#' @return The input table with `significant` and `direction` columns.
#' @export
annotate_interaction_deg <- function(
    result_table,
    padj_cutoff = 0.05,
    lfc_cutoff = 1) {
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

.deseq_result_table <- function(dds, coefficient, alpha) {
  result <- as.data.frame(
    DESeq2::results(dds, name = coefficient, alpha = alpha)
  )
  result$gene <- rownames(result)
  result <- result[c("gene", setdiff(colnames(result), "gene"))]
  rownames(result) <- NULL
  result
}
