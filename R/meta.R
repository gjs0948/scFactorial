#' Build a gene-level Meta-analysis input table
#'
#' @param celltype_results Named dataset-level DESeq2 results for one cell type.
#' @param result Result component containing the interaction coefficient.
#'
#' @return A long data frame containing gene, beta, SE, and dataset.
#' @export
build_meta_table <- function(
    celltype_results,
    result = "res_interaction") {
  .scf_assert_named_list(celltype_results, "celltype_results")
  rows <- Map(
    function(dataset_result, dataset_name) {
      if (!result %in% names(dataset_result)) {
        .scf_stop("Dataset `", dataset_name, "` has no `", result, "` component.")
      }
      table <- dataset_result[[result]]
      .scf_assert_columns(
        table,
        c("gene", "log2FoldChange", "lfcSE"),
        paste0("result for ", dataset_name)
      )
      data.frame(
        gene = as.character(table$gene),
        beta = as.numeric(table$log2FoldChange),
        se = as.numeric(table$lfcSE),
        dataset = dataset_name,
        stringsAsFactors = FALSE
      )
    },
    celltype_results,
    names(celltype_results)
  )
  dplyr::bind_rows(rows)
}

#' Run gene-wise random-effects Meta-analysis
#'
#' Fits a REML random-effects model to each gene and performs BH correction
#' across all successfully fitted genes.
#'
#' @param meta_table Output from [build_meta_table()].
#' @param min_studies Minimum number of valid datasets required per gene.
#' @param p_adjust_method Method passed to [stats::p.adjust()]. Defaults to BH.
#'
#' @return A list with BH-adjusted `summary`, per-gene `detail`, and `failures`.
#' @export
run_random_effects_meta <- function(
    meta_table,
    min_studies = 3,
    p_adjust_method = "BH") {
  .scf_require_namespace("metafor")
  .scf_assert_columns(meta_table, c("gene", "beta", "se", "dataset"), "meta_table")
  if (!is.numeric(min_studies) || length(min_studies) != 1L ||
      is.na(min_studies) || min_studies < 2) {
    .scf_stop("`min_studies` must be one number greater than or equal to 2.")
  }
  if (!p_adjust_method %in% stats::p.adjust.methods) {
    .scf_stop("Unknown `p_adjust_method`: ", p_adjust_method, ".")
  }

  gene_tables <- split(meta_table, meta_table$gene)
  details <- list()
  failures <- list()
  for (gene in names(gene_tables)) {
    gene_data <- gene_tables[[gene]]
    gene_data <- gene_data[
      is.finite(gene_data$beta) & is.finite(gene_data$se) & gene_data$se > 0,
      ,
      drop = FALSE
    ]
    if (nrow(gene_data) < min_studies) {
      next
    }
    fit <- tryCatch(.meta_one_gene(gene_data), error = function(error) error)
    if (inherits(fit, "error")) {
      failures[[gene]] <- data.frame(
        gene = gene,
        stage = "random_effects_meta",
        error = conditionMessage(fit),
        stringsAsFactors = FALSE
      )
      next
    }
    fit$summary$gene <- gene
    details[[gene]] <- fit
  }

  summary <- .scf_bind_rows(lapply(details, `[[`, "summary"))
  if (nrow(summary) > 0L) {
    summary <- .adjust_meta_pvalues(summary, method = p_adjust_method)
    summary <- summary[
      order(summary$padj, summary$pvalue, na.last = TRUE),
      c("gene", setdiff(colnames(summary), "gene")),
      drop = FALSE
    ]
    rownames(summary) <- NULL
  }
  message(
    "Random-effects Meta-analysis fitted ", nrow(summary),
    " genes; BH correction applied across successful fits."
  )
  list(
    summary = summary,
    detail = details,
    failures = .scf_bind_rows(failures),
    p_adjust_method = p_adjust_method
  )
}

.adjust_meta_pvalues <- function(summary, method = "BH") {
  .scf_assert_columns(summary, "pvalue", "meta summary")
  summary$padj <- stats::p.adjust(summary$pvalue, method = method)
  summary
}

#' Run GSEA on pooled random-effects estimates
#'
#' This performs GSEA on gene-level pooled effects. It does not treat pathway
#' NES values as effect sizes in a pathway-level random-effects model.
#'
#' @param meta_result Output from [run_random_effects_meta()].
#' @param hallmark_pathways Named Hallmark gene sets, or `NULL`.
#' @param immport_pathways Named ImmPort gene sets, or `NULL`.
#' @param rank_by Meta summary column used to rank genes.
#' @param min_size Minimum pathway size.
#' @param max_size Maximum pathway size.
#' @param ... Additional arguments passed to [run_gsea()].
#'
#' @return Hallmark and/or ImmPort fgsea results based on pooled effects.
#' @export
run_meta_gsea <- function(
    meta_result,
    hallmark_pathways = NULL,
    immport_pathways = NULL,
    rank_by = "pooled_beta",
    min_size = 10,
    max_size = 500,
    ...) {
  if (!is.list(meta_result) || !"summary" %in% names(meta_result)) {
    .scf_stop("`meta_result` must be output from `run_random_effects_meta()`." )
  }
  ranked <- make_ranked_gene_list(
    meta_result$summary,
    gene_col = "gene",
    score_col = rank_by
  )
  run_gsea(
    stats = ranked,
    hallmark_pathways = hallmark_pathways,
    immport_pathways = immport_pathways,
    min_size = min_size,
    max_size = max_size,
    ...
  )
}

.direction_consistency <- function(beta) {
  signs <- sign(beta)
  signs <- signs[signs != 0]
  if (length(signs) == 0L) {
    return(NA_real_)
  }
  max(mean(signs > 0), mean(signs < 0))
}

.meta_one_gene <- function(data) {
  fit <- metafor::rma(
    yi = beta,
    sei = se,
    data = data,
    method = "REML"
  )
  summary <- data.frame(
    pooled_beta = as.numeric(fit$b),
    pooled_se = as.numeric(fit$se),
    ci.lb = as.numeric(fit$ci.lb),
    ci.ub = as.numeric(fit$ci.ub),
    zval = as.numeric(fit$zval),
    pvalue = as.numeric(fit$pval),
    tau2 = as.numeric(fit$tau2),
    I2 = as.numeric(fit$I2),
    H2 = as.numeric(fit$H2),
    QE = as.numeric(fit$QE),
    QEp = as.numeric(fit$QEp),
    k = as.integer(fit$k),
    consistency = .direction_consistency(data$beta),
    stringsAsFactors = FALSE
  )
  list(
    summary = summary,
    model = fit,
    leave1out = metafor::leave1out(fit),
    forest_data = data
  )
}
