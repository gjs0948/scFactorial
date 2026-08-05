#' Build a ranked gene vector for fgsea
#'
#' @param result_table A result table containing gene identifiers and scores.
#' @param gene_col Gene identifier column.
#' @param score_col Numeric ranking column.
#'
#' @return A decreasing named numeric vector.
#' @export
make_ranked_gene_list <- function(
    result_table,
    gene_col = "gene",
    score_col = "log2FoldChange") {
  .scf_assert_columns(result_table, c(gene_col, score_col), "result_table")
  genes <- as.character(result_table[[gene_col]])
  scores <- as.numeric(result_table[[score_col]])
  keep <- !is.na(genes) & nzchar(genes) & is.finite(scores) & !duplicated(genes)
  ranked <- scores[keep]
  names(ranked) <- genes[keep]
  ranked <- sort(ranked, decreasing = TRUE)
  if (length(ranked) == 0L) {
    .scf_stop("No finite, uniquely named gene scores are available for GSEA.")
  }
  ranked
}

#' Run fgsea for one pathway collection
#'
#' @param pathways Named list of gene vectors.
#' @param stats Decreasing named numeric gene-level statistics.
#' @param min_size Minimum pathway size.
#' @param max_size Maximum pathway size.
#' @param ... Additional arguments passed to [fgsea::fgsea()].
#'
#' @return A data frame containing fgsea results.
#' @export
run_fgsea_collection <- function(
    pathways,
    stats,
    min_size = 10,
    max_size = 500,
    ...) {
  .scf_require_namespace("fgsea")
  .scf_assert_named_list(pathways, "pathways")
  if (!is.numeric(stats) || is.null(names(stats))) {
    .scf_stop("`stats` must be a named numeric vector.")
  }
  result <- fgsea::fgsea(
    pathways = pathways,
    stats = stats,
    minSize = min_size,
    maxSize = max_size,
    ...
  )
  as.data.frame(result)
}

#' Run Hallmark and ImmPort GSEA
#'
#' @param stats A named numeric gene-ranking vector.
#' @param hallmark_pathways Named Hallmark gene sets, or `NULL`.
#' @param immport_pathways Named ImmPort gene sets, or `NULL`.
#' @param min_size Minimum pathway size.
#' @param max_size Maximum pathway size.
#' @param ... Additional arguments passed to [run_fgsea_collection()].
#'
#' @return A named list containing requested GSEA collections.
#' @export
run_gsea <- function(
    stats,
    hallmark_pathways = NULL,
    immport_pathways = NULL,
    min_size = 10,
    max_size = 500,
    ...) {
  collections <- list(
    hallmark = hallmark_pathways,
    immport = immport_pathways
  )
  collections <- collections[!vapply(collections, is.null, logical(1))]
  if (length(collections) == 0L) {
    .scf_stop("At least one pathway collection must be supplied.")
  }
  lapply(
    collections,
    run_fgsea_collection,
    stats = stats,
    min_size = min_size,
    max_size = max_size,
    ...
  )
}

