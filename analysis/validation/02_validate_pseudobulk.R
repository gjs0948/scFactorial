#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
study <- if (length(args) >= 1L) args[[1L]] else stop("Usage: Rscript analysis/validation/02_validate_pseudobulk.R <study>", call. = FALSE)

source("analysis/validation/helpers.R")

columns <- validation_columns()
seu <- prepare_validation_seurat(load_validation_seurat(study))
output_dir <- validation_output_dir(study, "pseudobulk")

design <- scFactorial::check_design(
  seu = seu,
  sample_col = columns$sample_col,
  condition_col = columns$condition_col,
  celltype_col = columns$celltype_col,
  condition_map = validation_condition_map(),
  verbose = FALSE
)

if (!identical(design$status, "PASS")) {
  stop("Design must pass before pseudobulk validation.", call. = FALSE)
}

pseudobulk <- scFactorial::make_pseudobulk(
  seu = seu,
  design = design,
  assay = columns$assay,
  min_cells_per_sample = as.integer(Sys.getenv("SCFACTORIAL_MIN_CELLS_PER_SAMPLE", unset = "50")),
  min_total_cells = as.integer(Sys.getenv("SCFACTORIAL_MIN_TOTAL_CELLS", unset = "150")),
  verbose = FALSE
)

counts_ok <- vapply(
  pseudobulk$counts,
  function(mat) !anyNA(mat) && all(mat >= 0) && identical(colnames(mat), design$sample_summary$sample),
  logical(1)
)

spot_checks <- lapply(names(pseudobulk$counts), function(celltype) {
  mat <- pseudobulk$counts[[celltype]]
  gene <- rownames(mat)[[1L]]
  sample <- colnames(mat)[[1L]]
  keep <- design$cell_metadata$celltype == celltype & design$cell_metadata$sample == sample
  assay_counts <- scFactorial:::.scf_get_assay_counts(seu, columns$assay)
  assay_cells <- intersect(design$cell_metadata$cell[keep], colnames(assay_counts))
  expected <- sum(assay_counts[gene, assay_cells, drop = TRUE])
  observed <- unname(mat[gene, sample])
  data.frame(
    celltype = celltype,
    gene = gene,
    sample = sample,
    expected = expected,
    observed = observed,
    passed = identical(as.numeric(observed), as.numeric(expected)),
    stringsAsFactors = FALSE
  )
})
spot_checks <- if (length(spot_checks) > 0L) {
  do.call(rbind, spot_checks)
} else {
  data.frame(
    celltype = character(),
    gene = character(),
    sample = character(),
    expected = numeric(),
    observed = numeric(),
    passed = logical(),
    stringsAsFactors = FALSE
  )
}

summary <- data.frame(
  study = study,
  status = pseudobulk$status,
  retained_celltypes = length(pseudobulk$retained_celltypes),
  dropped_celltypes = length(pseudobulk$dropped_celltypes),
  all_matrices_valid = all(counts_ok),
  all_spot_checks_pass = all(spot_checks$passed),
  stringsAsFactors = FALSE
)

write_validation_artifacts(output_dir, "pseudobulk", pseudobulk, summary)
utils::write.csv(pseudobulk$celltype_qc, file.path(output_dir, "pseudobulk_qc.csv"), row.names = FALSE)
utils::write.csv(spot_checks, file.path(output_dir, "pseudobulk_spot_checks.csv"), row.names = FALSE)

if (!all(counts_ok) || !all(spot_checks$passed)) {
  stop("Pseudobulk validation failed for ", study, ".", call. = FALSE)
}

message("Pseudobulk validation passed for ", study, ". Results written to ", output_dir)
