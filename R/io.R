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
  if (validate) .scf_validate_result(value)
  value
}

.scf_validate_result <- function(x) {
  validators <- list(
    DesignSummary = validate_design_summary,
    PseudoBulk = validate_pseudobulk,
    InteractionResult = validate_interaction_result,
    EnrichmentResult = validate_enrichment_result,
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
