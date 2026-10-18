#' Create cell-type pseudobulk count matrices
#'
#' @param seu A Seurat object matching `design`.
#' @param design A PASS DesignSummary object.
#' @param assay Assay containing raw counts.
#' @param min_cells_per_sample Minimum cells required in every sample.
#' @param min_total_cells Minimum total cells required for a cell type.
#' @param aggregation_method Aggregation method. Version 0.1 supports `sum`.
#' @param celltypes Optional cell types to analyze.
#' @param sample_filter Sample eligibility policy. The default drops low-cell
#'   samples separately within each cell type; `strict_all_samples` reproduces
#'   the version 0.1 all-samples rule.
#' @param min_samples_per_condition Required eligible biological replicates in
#'   each factorial group. `NULL` inherits the design check threshold.
#' @param verbose Emit progress messages.
#'
#' @return A PseudoBulk object.
#' @export
make_pseudobulk <- function(
    seu,
    design,
    assay = "RNA",
    min_cells_per_sample = 50L,
    min_total_cells = 150L,
    aggregation_method = "sum",
    celltypes = NULL,
    sample_filter = c("eligible_by_celltype", "strict_all_samples"),
    min_samples_per_condition = NULL,
    verbose = TRUE) {
  .scf_require_namespace("SeuratObject")
  sample_filter <- match.arg(sample_filter)
  validate_design_summary(design)
  if (design$status != "PASS") {
    .scf_stop("`design` must have PASS status before pseudobulk aggregation.")
  }
  if (!inherits(seu, "Seurat")) {
    .scf_stop("`seu` must be a Seurat object.")
  }
  .scf_assert_scalar(assay, "assay", "character")
  .scf_assert_scalar(aggregation_method, "aggregation_method", "character")
  if (!assay %in% SeuratObject::Assays(seu)) {
    .scf_stop("Assay `", assay, "` is not present in `seu`.")
  }
  SeuratObject::DefaultAssay(seu) <- assay
  .scf_assert_scalar(min_cells_per_sample, "min_cells_per_sample", "numeric")
  .scf_assert_scalar(min_total_cells, "min_total_cells", "numeric")
  .scf_assert_scalar(verbose, "verbose", "logical")
  if (min_cells_per_sample < 0 || min_total_cells < 0) {
    .scf_stop("Cell-count thresholds must be non-negative.")
  }
  if (is.null(min_samples_per_condition)) {
    min_samples_per_condition <- design$parameters$min_samples_per_condition %||%
      design$parameters$min_samples %||% 3L
  }
  .scf_assert_scalar(min_samples_per_condition, "min_samples_per_condition", "numeric")
  if (min_samples_per_condition < 1 || min_samples_per_condition %% 1 != 0) {
    .scf_stop("`min_samples_per_condition` must be a positive integer.")
  }
  if (!identical(aggregation_method, "sum")) {
    .scf_stop("Version 0.1 supports only `aggregation_method = \"sum\"`.")
  }
  if (!setequal(design$cell_metadata$cell, colnames(seu))) {
    .scf_stop("DesignSummary cells no longer match the Seurat object.")
  }
  count_matrix <- .scf_get_assay_counts(seu, assay)
  assay_cells <- colnames(count_matrix)
  assay_cell_metadata <- design$cell_metadata[
    match(assay_cells, design$cell_metadata$cell),
    ,
    drop = FALSE
  ]
  if (anyNA(assay_cell_metadata$cell)) {
    .scf_stop("Assay counts include cells that are missing from `design`.")
  }

  all_samples <- design$sample_summary$sample
  available_celltypes <- unique(design$cell_metadata$celltype)
  available_celltypes <- available_celltypes[!is.na(available_celltypes)]
  if (is.null(celltypes)) {
    celltypes <- available_celltypes
  } else {
    if (!is.character(celltypes) || anyNA(celltypes) || any(!nzchar(celltypes))) {
      .scf_stop("`celltypes` must be NULL or a non-missing character vector.")
    }
    celltypes <- unique(as.character(celltypes))
    unknown <- setdiff(celltypes, available_celltypes)
    if (length(unknown) > 0L) {
      .scf_stop("Unknown cell type(s): ", paste(unknown, collapse = ", "), ".")
    }
  }
  if (length(celltypes) == 0L) {
    .scf_stop("No cell types were selected for pseudobulk aggregation.")
  }

  counts <- list()
  celltype_sample_data <- list()
  qc_rows <- vector("list", length(celltypes))
  sample_qc_rows <- vector("list", length(celltypes))
  messages <- list()
  for (index in seq_along(celltypes)) {
    celltype <- celltypes[[index]]
    cell_rows <- design$cell_metadata$celltype == celltype &
      !is.na(design$cell_metadata$celltype)
    cells <- design$cell_metadata$cell[cell_rows]
    assay_index <- match(cells, assay_cells, nomatch = 0L)
    assay_keep <- assay_index > 0L
    assay_cells_for_type <- assay_cells[assay_index[assay_keep]]
    samples <- design$cell_metadata$sample[cell_rows][assay_keep]
    per_sample <- table(factor(samples, levels = all_samples))
    total_cells <- length(assay_cells_for_type)
    eligible <- per_sample >= min_cells_per_sample
    sample_pass <- if (sample_filter == "strict_all_samples") all(eligible) else TRUE
    eligible_samples <- if (sample_filter == "strict_all_samples") all_samples else all_samples[eligible]
    eligible_data <- design$sample_summary[match(eligible_samples, design$sample_summary$sample), , drop = FALSE]
    group_n <- table(factor(eligible_data$condition, levels = .scf_condition_levels))
    replication_pass <- all(group_n >= min_samples_per_condition)
    total_pass <- total_cells >= min_total_cells
    retained <- sample_pass && replication_pass && total_pass
    reason <- if (retained) {
      NA_character_
    } else {
      paste(
        c(
          if (!sample_pass) "min_cells_per_sample" else NULL,
          if (!replication_pass) "min_samples_per_condition" else NULL,
          if (!total_pass) "min_total_cells" else NULL
        ),
        collapse = ";"
      )
    }

    if (retained) {
      aggregated <- tryCatch({
        eligible_cells <- samples %in% eligible_samples
        value <- .scf_aggregate_counts(
          counts = count_matrix[, assay_cells_for_type[eligible_cells], drop = FALSE],
          samples = samples[eligible_cells],
          all_samples = eligible_samples
        )
        value
      }, error = function(error) error)
      if (inherits(aggregated, "error")) {
        retained <- FALSE
        reason <- "aggregation_error"
        messages[[celltype]] <- data.frame(
          level = "ERROR", stage = "pseudobulk", item = celltype,
          message = conditionMessage(aggregated), stringsAsFactors = FALSE
        )
      } else {
        counts[[celltype]] <- aggregated
        celltype_sample_data[[celltype]] <- eligible_data
      }
    }
    qc_rows[[index]] <- data.frame(
      celltype = celltype,
      total_cells = total_cells,
      n_samples = length(all_samples),
      n_eligible_samples = length(eligible_samples),
      n_control = unname(group_n[["Control"]]),
      n_condition_a = unname(group_n[["ConditionA"]]),
      n_condition_b = unname(group_n[["ConditionB"]]),
      n_combination = unname(group_n[["Combination"]]),
      min_cells_in_sample = min(per_sample),
      max_cells_in_sample = max(per_sample),
      passed_samples = sum(per_sample >= min_cells_per_sample),
      all_samples_pass = sample_pass,
      total_cells_pass = total_pass,
      retained = retained,
      reason = reason,
      stringsAsFactors = FALSE
    )
    sample_qc_rows[[index]] <- data.frame(
      celltype = celltype, sample = all_samples,
      condition = design$sample_summary$condition[match(all_samples, design$sample_summary$sample)],
      n_cells = as.integer(per_sample), eligible = as.logical(eligible),
      retained = all_samples %in% eligible_samples & retained,
      reason = ifelse(eligible, ifelse(retained, NA_character_, reason), "min_cells_per_sample"),
      stringsAsFactors = FALSE
    )
    if (verbose) {
      message(if (retained) "Retained " else "Skipped ", celltype, ".")
    }
  }
  celltype_qc <- dplyr::bind_rows(qc_rows)
  result <- .new_pseudobulk(
    counts = counts,
    sample_data = design$sample_summary,
    celltype_sample_data = celltype_sample_data,
    sample_qc = dplyr::bind_rows(sample_qc_rows),
    design_table = design$design_table,
    celltype_qc = celltype_qc,
    aggregation = list(assay = assay, method = aggregation_method),
    parameters = list(
      assay = assay,
      min_cells_per_sample = as.integer(min_cells_per_sample),
      min_total_cells = as.integer(min_total_cells),
      aggregation_method = aggregation_method,
      celltypes = celltypes
      , sample_filter = sample_filter
      , min_samples_per_condition = as.integer(min_samples_per_condition)
    ),
    provenance = .scf_new_provenance(match.call()),
    messages = if (length(messages) > 0L) .scf_bind_rows(messages) else NULL
  )
  if (verbose) {
    message("Pseudobulk ", result$status, ": ", length(counts), " retained cell type(s).")
  }
  result
}

.scf_get_assay_counts <- function(seu, assay) {
  assay_object <- seu[[assay]]
  layer_result <- tryCatch(
    SeuratObject::LayerData(assay_object, layer = "counts"),
    error = function(error) error
  )
  if (!inherits(layer_result, "error")) {
    return(layer_result)
  }
  slot_result <- tryCatch(
    SeuratObject::GetAssayData(assay_object, slot = "counts"),
    error = function(error) error
  )
  if (inherits(slot_result, "error")) {
    .scf_stop(
      "Unable to access raw counts for assay `", assay, "`: ",
      conditionMessage(slot_result), "."
    )
  }
  slot_result
}

.scf_aggregate_counts <- function(counts, samples, all_samples) {
  if (ncol(counts) != length(samples)) {
    .scf_stop("Counts columns and sample assignments must have the same length.")
  }
  if (ncol(counts) == 0L) {
    .scf_stop("No assay cells are available for aggregation.")
  }
  unknown_samples <- setdiff(unique(as.character(samples)), all_samples)
  if (length(unknown_samples) > 0L) {
    .scf_stop(
      "Cell sample assignments are absent from `all_samples`: ",
      paste(unknown_samples, collapse = ", "), "."
    )
  }
  groups <- factor(samples, levels = all_samples)
  membership <- Matrix::sparseMatrix(
    i = seq_along(groups),
    j = as.integer(groups),
    x = 1,
    dims = c(length(groups), length(all_samples)),
    dimnames = list(NULL, all_samples)
  )
  aggregated <- counts %*% membership
  if (inherits(aggregated, "Matrix")) {
    aggregated@x <- round(aggregated@x)
  } else {
    aggregated <- round(aggregated)
  }
  aggregated
}
