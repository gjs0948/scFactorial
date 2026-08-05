#' Extract one cell type across datasets
#'
#' @param interaction_results Named list of dataset-level cell-type results.
#' @param celltype Cell-type name to extract.
#'
#' @return A named list containing datasets in which the cell type is present.
#' @export
extract_celltype_results <- function(interaction_results, celltype) {
  .scf_assert_named_list(interaction_results, "interaction_results")
  extracted <- lapply(interaction_results, function(dataset) dataset[[celltype]])
  extracted[!vapply(extracted, is.null, logical(1))]
}

#' Build a cross-dataset gene statistic matrix
#'
#' @param celltype_results Named list of dataset-level DESeq2 result lists.
#' @param value Column to collect.
#' @param result Result component to use.
#'
#' @return A data frame with one row per gene and one column per dataset.
#' @export
build_gene_matrix <- function(
    celltype_results,
    value = "log2FoldChange",
    result = "res_interaction") {
  .scf_assert_named_list(celltype_results, "celltype_results")
  tables <- Map(
    function(dataset_result, dataset_name) {
      if (!result %in% names(dataset_result)) {
        .scf_stop("Dataset `", dataset_name, "` has no `", result, "` component.")
      }
      table <- dataset_result[[result]]
      .scf_assert_columns(table, c("gene", value), paste0("result for ", dataset_name))
      output <- table[c("gene", value)]
      colnames(output)[[2L]] <- dataset_name
      output
    },
    celltype_results,
    names(celltype_results)
  )
  Reduce(function(x, y) merge(x, y, by = "gene", all = TRUE), tables)
}

#' Calculate the existing cross-dataset gene conservation score
#'
#' @param logfc_matrix Gene-by-dataset log2-fold-change data frame.
#' @param padj_matrix Gene-by-dataset adjusted-P-value data frame.
#' @param padj_cutoff Per-dataset adjusted-P-value cutoff.
#' @param min_datasets Minimum number of datasets in which a gene is observed.
#'
#' @return A data frame ranked by absolute conservation score.
#' @export
find_conserved_genes <- function(
    logfc_matrix,
    padj_matrix,
    padj_cutoff = 0.05,
    min_datasets = 3) {
  aligned <- .align_value_matrices(logfc_matrix, padj_matrix, "gene")
  values <- aligned$values
  padj <- aligned$padj
  n_total <- ncol(values)
  n_obs <- rowSums(!is.na(values))
  keep <- n_obs >= min_datasets
  values <- values[keep, , drop = FALSE]
  padj <- padj[keep, , drop = FALSE]
  n_obs <- n_obs[keep]
  identifiers <- aligned$identifier[keep]

  mean_value <- rowMeans(values, na.rm = TRUE)
  median_value <- apply(values, 1L, stats::median, na.rm = TRUE)
  n_positive <- rowSums(values > 0, na.rm = TRUE)
  n_negative <- rowSums(values < 0, na.rm = TRUE)
  consistency <- pmax(n_positive, n_negative) / n_obs
  n_significant <- rowSums(padj < padj_cutoff, na.rm = TRUE)
  score <- mean_value * consistency^2 * sqrt(n_obs / n_total) * (1 + n_significant)

  output <- data.frame(
    gene = identifiers,
    direction = ifelse(n_positive >= n_negative, "Up", "Down"),
    n_obs = n_obs,
    n_pos = n_positive,
    n_neg = n_negative,
    n_sig = n_significant,
    consistency_rate = round(consistency, 3L),
    mean_logFC = round(mean_value, 4L),
    median_logFC = round(median_value, 4L),
    conservation_score = round(score, 4L),
    abs_score = abs(round(score, 4L)),
    stringsAsFactors = FALSE
  )
  output[order(output$abs_score, decreasing = TRUE), , drop = FALSE]
}

#' Build cross-dataset fgsea matrices
#'
#' @param celltype_results Named list of dataset-level DESeq2 result lists.
#' @param pathways Named gene-set list.
#' @param result Result component used to rank genes.
#' @param min_size Minimum pathway size.
#' @param max_size Maximum pathway size.
#'
#' @return A data frame containing dataset-specific NES and adjusted P values.
#' @export
build_gsea_matrix <- function(
    celltype_results,
    pathways,
    result = "res_interaction",
    min_size = 10,
    max_size = 500) {
  .scf_assert_named_list(celltype_results, "celltype_results")
  tables <- Map(
    function(dataset_result, dataset_name) {
      ranked <- make_ranked_gene_list(dataset_result[[result]])
      gsea <- run_fgsea_collection(
        pathways = pathways,
        stats = ranked,
        min_size = min_size,
        max_size = max_size
      )
      .scf_assert_columns(gsea, c("pathway", "NES", "padj"), "fgsea result")
      output <- gsea[c("pathway", "NES", "padj")]
      colnames(output) <- c(
        "pathway",
        paste0(dataset_name, "_NES"),
        paste0(dataset_name, "_padj")
      )
      output
    },
    celltype_results,
    names(celltype_results)
  )
  Reduce(function(x, y) merge(x, y, by = "pathway", all = TRUE), tables)
}

#' Calculate the existing cross-dataset pathway conservation score
#'
#' @param gsea_matrix Output from [build_gsea_matrix()].
#' @param padj_cutoff Per-dataset adjusted-P-value cutoff.
#' @param min_datasets Minimum number of datasets in which a pathway appears.
#'
#' @return A data frame ranked by absolute conservation score.
#' @export
find_conserved_pathways <- function(
    gsea_matrix,
    padj_cutoff = 0.05,
    min_datasets = 3) {
  nes_columns <- grep("_NES$", colnames(gsea_matrix), value = TRUE)
  padj_columns <- sub("_NES$", "_padj", nes_columns)
  .scf_assert_columns(gsea_matrix, c("pathway", nes_columns, padj_columns), "gsea_matrix")
  nes <- as.matrix(gsea_matrix[nes_columns])
  padj <- as.matrix(gsea_matrix[padj_columns])
  storage.mode(nes) <- "double"
  storage.mode(padj) <- "double"
  n_total <- ncol(nes)
  n_obs <- rowSums(!is.na(nes))
  keep <- n_obs >= min_datasets
  nes <- nes[keep, , drop = FALSE]
  padj <- padj[keep, , drop = FALSE]
  n_obs <- n_obs[keep]

  mean_nes <- rowMeans(nes, na.rm = TRUE)
  median_nes <- apply(nes, 1L, stats::median, na.rm = TRUE)
  n_positive <- rowSums(nes > 0, na.rm = TRUE)
  n_negative <- rowSums(nes < 0, na.rm = TRUE)
  consistency <- pmax(n_positive, n_negative) / n_obs
  n_significant <- rowSums(padj < padj_cutoff, na.rm = TRUE)
  score <- mean_nes * consistency^2 * sqrt(n_obs / n_total) * (1 + n_significant)

  output <- data.frame(
    pathway = gsea_matrix$pathway[keep],
    direction = ifelse(n_positive >= n_negative, "Activated", "Suppressed"),
    n_obs = n_obs,
    n_pos = n_positive,
    n_neg = n_negative,
    n_sig = n_significant,
    consistency_rate = round(consistency, 3L),
    mean_NES = round(mean_nes, 4L),
    median_NES = round(median_nes, 4L),
    conservation_score = round(score, 4L),
    abs_score = abs(round(score, 4L)),
    stringsAsFactors = FALSE
  )
  output[order(output$abs_score, decreasing = TRUE), , drop = FALSE]
}

#' Run gene and pathway conservation analyses
#'
#' @param celltype_results Named dataset-level results for one cell type.
#' @param hallmark_pathways Named Hallmark gene sets.
#' @param immport_pathways Named ImmPort gene sets.
#' @param padj_cutoff Per-dataset adjusted-P-value cutoff.
#' @param min_datasets Minimum number of datasets required.
#' @param min_size Minimum fgsea pathway size.
#' @param max_size Maximum fgsea pathway size.
#'
#' @return Gene matrices, GSEA matrices, and conservation result tables.
#' @export
run_conservation_analysis <- function(
    celltype_results,
    hallmark_pathways,
    immport_pathways,
    padj_cutoff = 0.05,
    min_datasets = 3,
    min_size = 10,
    max_size = 500) {
  logfc_matrix <- build_gene_matrix(celltype_results, "log2FoldChange")
  padj_matrix <- build_gene_matrix(celltype_results, "padj")
  hallmark_matrix <- build_gsea_matrix(
    celltype_results, hallmark_pathways,
    min_size = min_size, max_size = max_size
  )
  immport_matrix <- build_gsea_matrix(
    celltype_results, immport_pathways,
    min_size = min_size, max_size = max_size
  )
  list(
    logFC_matrix = logfc_matrix,
    padj_matrix = padj_matrix,
    hallmark_matrix = hallmark_matrix,
    immport_matrix = immport_matrix,
    conserved_gene = find_conserved_genes(
      logfc_matrix, padj_matrix, padj_cutoff, min_datasets
    ),
    conserved_hallmark = find_conserved_pathways(
      hallmark_matrix, padj_cutoff, min_datasets
    ),
    conserved_immport = find_conserved_pathways(
      immport_matrix, padj_cutoff, min_datasets
    )
  )
}

.align_value_matrices <- function(value_matrix, padj_matrix, identifier) {
  .scf_assert_columns(value_matrix, identifier, "value_matrix")
  .scf_assert_columns(padj_matrix, identifier, "padj_matrix")
  dataset_columns <- setdiff(colnames(value_matrix), identifier)
  if (!setequal(dataset_columns, setdiff(colnames(padj_matrix), identifier))) {
    .scf_stop("Value and adjusted-P-value matrices must contain the same datasets.")
  }
  padj_matrix <- padj_matrix[match(value_matrix[[identifier]], padj_matrix[[identifier]]), ]
  values <- as.matrix(value_matrix[dataset_columns])
  padj <- as.matrix(padj_matrix[dataset_columns])
  storage.mode(values) <- "double"
  storage.mode(padj) <- "double"
  list(identifier = value_matrix[[identifier]], values = values, padj = padj)
}

