#' Create strict cell-type pseudobulk count matrices
#'
#' A cell type is retained only when every sample has at least the requested
#' number of cells and the total cell count passes the requested threshold.
#'
#' @param seu A Seurat object.
#' @param metadata Output from [prepare_factorial_metadata()].
#' @param assay Assay containing raw counts.
#' @param min_cells_per_sample Minimum cells required in every sample.
#' @param min_total_cells Minimum total cells required for a cell type.
#'
#' @return A list containing `pseudobulk`, `qc`, and `sample_metadata`.
#' @export
make_pseudobulk <- function(
    seu,
    metadata,
    assay = "RNA",
    min_cells_per_sample = 50,
    min_total_cells = 200) {
  .scf_require_namespace("Seurat")
  .scf_assert_scalar(min_cells_per_sample, "min_cells_per_sample", "numeric")
  .scf_assert_scalar(min_total_cells, "min_total_cells", "numeric")
  if (min_cells_per_sample < 0 || min_total_cells < 0) {
    .scf_stop("Cell-count thresholds must be non-negative.")
  }
  if (!is.list(metadata) ||
      !all(c("cell_metadata", "sample_metadata") %in% names(metadata))) {
    .scf_stop("`metadata` must be output from `prepare_factorial_metadata()`." )
  }
  cell_metadata <- metadata$cell_metadata
  sample_metadata <- metadata$sample_metadata
  if (!setequal(cell_metadata$cell, colnames(seu))) {
    .scf_stop("Prepared metadata cells no longer match the Seurat object.")
  }

  all_samples <- sample_metadata$sample
  aggregate_ids <- sprintf("SCF%06d", seq_along(all_samples))
  names(aggregate_ids) <- all_samples
  celltypes <- unique(cell_metadata$celltype)
  pseudobulk <- list()
  qc_rows <- vector("list", length(celltypes))

  for (index in seq_along(celltypes)) {
    celltype <- celltypes[[index]]
    cells <- cell_metadata$cell[cell_metadata$celltype == celltype]
    sample_for_cell <- cell_metadata$sample[cell_metadata$celltype == celltype]
    cells_per_sample <- table(factor(sample_for_cell, levels = all_samples))
    total_cells <- length(cells)
    all_samples_pass <- all(cells_per_sample >= min_cells_per_sample)
    retained <- all_samples_pass && total_cells >= min_total_cells

    qc_rows[[index]] <- data.frame(
      celltype = celltype,
      total_cells = total_cells,
      n_samples = length(all_samples),
      min_cells_in_sample = min(cells_per_sample),
      max_cells_in_sample = max(cells_per_sample),
      all_samples_pass = all_samples_pass,
      passed_samples = sum(cells_per_sample >= min_cells_per_sample),
      retained = retained,
      stringsAsFactors = FALSE
    )
    if (!retained) {
      message("Skipped ", celltype, ": cell-count QC failed.")
      next
    }

    subset_object <- subset(seu, cells = cells)
    subset_samples <- cell_metadata$sample[
      match(colnames(subset_object), cell_metadata$cell)
    ]
    subset_object[[".scf_group"]] <- unname(aggregate_ids[subset_samples])
    aggregated <- Seurat::AggregateExpression(
      subset_object,
      assays = assay,
      return.seurat = FALSE,
      group.by = ".scf_group"
    )[[assay]]

    expected_ids <- unname(aggregate_ids[all_samples])
    missing_ids <- setdiff(expected_ids, colnames(aggregated))
    if (length(missing_ids) > 0L) {
      missing_samples <- all_samples[match(missing_ids, expected_ids)]
      .scf_stop(
        "Aggregated matrix for `", celltype,
        "` is missing sample(s): ", paste(missing_samples, collapse = ", "), "."
      )
    }
    aggregated <- aggregated[, expected_ids, drop = FALSE]
    colnames(aggregated) <- all_samples
    pseudobulk[[celltype]] <- aggregated
    message(
      "Retained ", celltype, ": ", total_cells,
      " cells; minimum ", min(cells_per_sample), " per sample."
    )
  }

  qc <- dplyr::bind_rows(qc_rows)
  message("Retained ", length(pseudobulk), " of ", length(celltypes), " cell types.")
  list(
    pseudobulk = pseudobulk,
    qc = qc,
    sample_metadata = sample_metadata
  )
}
