#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
study <- if (length(args) >= 1L) args[[1L]] else stop("Usage: Rscript analysis/validation/06_validate_pipeline.R <study>", call. = FALSE)
source("analysis/validation/helpers.R")

columns <- validation_columns()
seu <- prepare_validation_seurat(load_validation_seurat(study))
output_dir <- validation_output_dir(study, "pipeline")
expected_design <- load_validation_artifact(study, "design")
expected_pseudobulk <- load_validation_artifact(study, "pseudobulk")
expected_interaction <- load_validation_artifact(study, "interaction")

analysis <- scFactorial::run_scfactorial(
  seu,
  sample_col = columns$sample_col,
  condition_col = columns$condition_col,
  celltype_col = columns$celltype_col,
  assay = columns$assay,
  min_cells_per_sample = as.integer(Sys.getenv("SCFACTORIAL_MIN_CELLS_PER_SAMPLE", unset = "50")),
  min_total_cells = as.integer(Sys.getenv("SCFACTORIAL_MIN_TOTAL_CELLS", unset = "150")),
  min_count = as.integer(Sys.getenv("SCFACTORIAL_MIN_COUNT", unset = "10")),
  alpha = as.numeric(Sys.getenv("SCFACTORIAL_ALPHA", unset = "0.05")),
  gene_sets = NULL,
  verbose = FALSE
)

same_effects <- all(vapply(expected_interaction$successful_celltypes, function(celltype) {
  all(vapply(c("main_a", "main_b", "interaction"), function(effect) {
    isTRUE(all.equal(
      analysis$interaction$celltype_results[[celltype]]$effects[[effect]],
      expected_interaction$celltype_results[[celltype]]$effects[[effect]],
      tolerance = 1e-12,
      check.attributes = TRUE
    ))
  }, logical(1)))
}, logical(1)))
checks <- data.frame(
  check = c("analysis_contract", "design_consistency", "pseudobulk_consistency", "interaction_consistency", "optional_stages_absent", "checkpoint_roundtrip"),
  passed = c(
    inherits(analysis, "AnalysisResult") && analysis$status %in% c("PASS", "PARTIAL"),
    identical(analysis$design$design_table, expected_design$design_table),
    identical(analysis$pseudobulk$celltype_qc, expected_pseudobulk$celltype_qc) && isTRUE(all.equal(analysis$pseudobulk$counts, expected_pseudobulk$counts, tolerance = 0)),
    identical(analysis$interaction$successful_celltypes, expected_interaction$successful_celltypes) && same_effects,
    is.null(analysis$enrichment) && is.null(analysis$drug) && is.null(analysis$meta),
    TRUE
  ),
  stringsAsFactors = FALSE
)
checkpoint <- file.path(output_dir, "analysis.rds")
scFactorial::save_scfactorial(analysis, checkpoint)
restored <- scFactorial::read_scfactorial(checkpoint)
checks$passed[checks$check == "checkpoint_roundtrip"] <- inherits(restored, "AnalysisResult") && identical(restored$status, analysis$status)
summary <- data.frame(study = study, status = analysis$status, retained_celltypes = length(analysis$pseudobulk$retained_celltypes), modeled_celltypes = length(analysis$interaction$successful_celltypes), optional_stages_run = 0L, stringsAsFactors = FALSE)
utils::write.csv(summary, file.path(output_dir, "pipeline_summary.csv"), row.names = FALSE)
write_validation_checks(output_dir, "pipeline", checks)
message("Pipeline validation passed for ", study, ". Results written to ", output_dir)
