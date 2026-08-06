#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
study <- if (length(args) >= 1L) args[[1L]] else stop("Usage: Rscript analysis/validation/01_validate_design.R <study>", call. = FALSE)

source("analysis/validation/helpers.R")

columns <- validation_columns()
seu <- prepare_validation_seurat(load_validation_seurat(study))
output_dir <- validation_output_dir(study, "design")

design <- scFactorial::check_design(
  seu = seu,
  sample_col = columns$sample_col,
  condition_col = columns$condition_col,
  celltype_col = columns$celltype_col,
  condition_map = validation_condition_map(),
  verbose = FALSE
)

checks <- data.frame(
  check = c(
    "status_pass",
    "four_conditions",
    "unique_samples",
    "minimum_samples",
    "design_cell_total",
    "sample_cell_total",
    "celltype_cell_total"
  ),
  passed = c(
    identical(design$status, "PASS"),
    identical(sort(design$design_table$condition), sort(scFactorial:::.scf_condition_levels)),
    !anyDuplicated(design$sample_summary$sample),
    all(design$design_table$n_samples >= 3L),
    sum(design$design_table$n_cells) == nrow(design$cell_metadata[!is.na(design$cell_metadata$condition), , drop = FALSE]),
    sum(design$sample_summary$n_cells) == sum(!is.na(design$cell_metadata$sample) & nzchar(design$cell_metadata$sample)),
    sum(design$celltype_summary$n_cells) == sum(stats::complete.cases(design$cell_metadata) & nzchar(design$cell_metadata$celltype))
  ),
  stringsAsFactors = FALSE
)

summary <- data.frame(
  study = study,
  status = design$status,
  n_samples = nrow(design$sample_summary),
  n_cells = nrow(design$cell_metadata),
  n_celltypes = length(unique(design$cell_metadata$celltype[!is.na(design$cell_metadata$celltype)])),
  qc_errors = sum(!design$qc$passed & design$qc$severity == "ERROR"),
  qc_warnings = sum(!design$qc$passed & design$qc$severity == "WARNING"),
  stringsAsFactors = FALSE
)

write_validation_artifacts(output_dir, "design", design, summary)
utils::write.csv(design$qc, file.path(output_dir, "design_qc.csv"), row.names = FALSE)
utils::write.csv(checks, file.path(output_dir, "design_checks.csv"), row.names = FALSE)

if (!all(checks$passed)) {
  stop("Design validation failed for ", study, ".", call. = FALSE)
}

message("Design validation passed for ", study, ". Results written to ", output_dir)
