#' Save and restore scFactorial results
#'
#' @param x A scFactorial result object.
#' @param file Path to an RDS file.
#' @param compress Compression passed to [saveRDS()].
#'
#' @return `save_scfactorial()` invisibly returns `file`.
#' @export
save_scfactorial <- function(x, file, compress = TRUE) {
  .scf_validate_result(x)
  .scf_assert_scalar(file, "file", "character")
  .scf_assert_scalar(compress, "compress", "logical")
  saveRDS(x, file = file, compress = compress)
  invisible(file)
}

#' @param validate Validate the restored object schema.
#'
#' @return `read_scfactorial()` returns the restored result object.
#' @rdname save_scfactorial
#' @export
read_scfactorial <- function(file, validate = TRUE) {
  .scf_assert_scalar(file, "file", "character")
  .scf_assert_scalar(validate, "validate", "logical")
  if (!file.exists(file)) .scf_stop("Result file does not exist: ", file, ".")
  value <- readRDS(file)
  value <- .scf_migrate_result(value)
  if (validate) .scf_validate_result(value)
  value
}

.scf_migrate_result <- function(x) {
  if (!is.list(x)) return(x)
  original <- x$schema_version
  if (identical(original, "0.1.0")) {
    if (inherits(x, "PseudoBulk")) {
      if (is.null(x$counts) || is.null(x$sample_data)) .scf_stop("Cannot migrate legacy PseudoBulk without counts and sample_data.")
      x$celltype_sample_data <- lapply(x$counts, function(mat) {
        if (is.null(colnames(mat)) || !all(colnames(mat) %in% x$sample_data$sample))
          .scf_stop("Cannot safely recover cell-type sample metadata from legacy PseudoBulk.")
        x$sample_data[match(colnames(mat), x$sample_data$sample), , drop = FALSE]
      })
      x$sample_qc <- data.frame()
    }
    if (inherits(x, "InteractionResult") && is.null(x$celltype_sample_data)) {
      x$celltype_sample_data <- lapply(x$celltype_results, function(z) x$sample_data)
    }
    if (inherits(x, "AnalysisResult")) {
      for (field in c("design", "pseudobulk", "interaction", "enrichment", "drug", "meta"))
        if (!is.null(x[[field]])) x[[field]] <- .scf_migrate_result(x[[field]])
    }
    x$schema_version <- .scf_schema_version
    x$provenance$migration <- list(from = original, to = .scf_schema_version, migrated_at = as.POSIXct(Sys.time(), tz = "UTC"))
  }
  x
}

.scf_validate_result <- function(x) {
  validators <- list(
    SampleDesignAudit = .scf_validate_sample_audit,
    DesignSummary = validate_design_summary,
    PseudoBulk = validate_pseudobulk,
    InteractionResult = validate_interaction_result,
    AbundanceInteractionResult = validate_abundance_interaction_result,
    ProgramScore = validate_program_score,
    ProgramInteractionResult = validate_program_interaction_result,
    ProgramMetaResult = validate_program_meta_result,
    EnrichmentResult = validate_enrichment_result,
    PathwayConcordanceResult = validate_pathway_concordance_result,
    DrugResult = validate_drug_result,
    MetaResult = validate_meta_result,
    AnalysisResult = validate_analysis_result
  )
  matched <- names(validators)[vapply(
    names(validators), function(class_name) inherits(x, class_name), logical(1)
  )]
  if (length(matched) == 0L) .scf_stop("`x` is not a recognized scFactorial result object.")
  validators[[matched[[1L]]]](x)
  invisible(x)
}
