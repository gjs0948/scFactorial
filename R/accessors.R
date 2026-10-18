#' Inspect a scFactorial result
#'
#' @param x A scFactorial result object.
#'
#' @return `result_status()` returns one of `PASS`, `PARTIAL`, or `FAIL`.
#'   `result_messages()` returns the standardized message table.
#' @export
result_status <- function(x) {
  .scf_validate_common(x)
  x$status
}

#' @rdname result_status
#' @export
result_messages <- function(x) {
  .scf_validate_common(x)
  x$messages
}

#' Extract quality-control tables
#'
#' @param x A SampleDesignAudit, DesignSummary, PseudoBulk, InteractionResult,
#'   or AnalysisResult.
#'
#' @return A data frame containing the QC table for the selected stage.
#' @export
get_qc <- function(x) {
  if (inherits(x, "SampleDesignAudit")) return(x$qc)
  if (inherits(x, "AnalysisResult")) {
    if (!is.null(x$pseudobulk)) return(x$pseudobulk$celltype_qc)
    return(x$design$qc)
  }
  if (inherits(x, "DesignSummary")) return(x$qc)
  if (inherits(x, "PseudoBulk")) return(x$celltype_qc)
  if (inherits(x, "InteractionResult")) return(x$pseudobulk_qc)
  .scf_stop("`x` does not contain a QC table.")
}

#' Extract pseudobulk count matrices
#'
#' @param x A PseudoBulk or AnalysisResult object.
#' @param celltype Optional cell types to select.
#'
#' @return A named list of count matrices.
#' @export
get_counts <- function(x, celltype = NULL) {
  stage <- .scf_stage(x, "pseudobulk", "PseudoBulk")
  .scf_select_named(stage$counts, celltype, "cell type")
}

#' Extract fitted factorial effects
#'
#' @param x An InteractionResult or AnalysisResult object.
#' @param effect One of `interaction`, `main_a`, or `main_b`.
#' @param celltype Optional cell types to select.
#'
#' @return A named list of standardized gene-level result tables.
#' @export
get_effects <- function(
    x,
    effect = c("interaction", "main_a", "main_b"),
    celltype = NULL) {
  effect <- match.arg(effect)
  stage <- .scf_stage(x, "interaction", "InteractionResult")
  selected <- .scf_select_named(stage$celltype_results, celltype, "cell type")
  lapply(selected, function(value) value$effects[[effect]])
}

#' Extract fitted model objects
#'
#' @param x An InteractionResult, MetaResult, or AnalysisResult object.
#' @param celltype Optional cell types to select.
#' @param stage Select interaction or meta models for an AnalysisResult.
#'
#' @return A named list of model objects, nested by gene for MetaResult.
#' @export
get_models <- function(
    x,
    celltype = NULL,
    stage = c("interaction", "meta")) {
  if (inherits(x, "AnalysisResult")) {
    stage <- match.arg(stage)
    x <- .scf_stage(x, stage, if (stage == "interaction") "InteractionResult" else "MetaResult")
  }
  if (inherits(x, "InteractionResult")) {
    selected <- .scf_select_named(x$celltype_results, celltype, "cell type")
    return(lapply(selected, `[[`, "model"))
  }
  if (inherits(x, "MetaResult")) {
    selected <- .scf_select_named(x$celltype_results, celltype, "cell type")
    return(lapply(selected, `[[`, "models"))
  }
  .scf_stop("`x` must contain interaction or meta models.")
}

#' Extract enrichment results
#'
#' @param x An EnrichmentResult or AnalysisResult object.
#' @param celltype Optional cell types to select.
#'
#' @return A named list of enrichment tables.
#' @export
get_enrichment <- function(x, celltype = NULL) {
  stage <- .scf_stage(x, "enrichment", "EnrichmentResult")
  .scf_select_named(stage$results, celltype, "cell type")
}

#' Extract drug-repositioning results
#'
#' @param x A DrugResult or AnalysisResult object.
#' @param level Return cell-type or aggregate results.
#'
#' @return A standardized drug result data frame.
#' @export
get_drugs <- function(x, level = c("celltype", "aggregate")) {
  level <- match.arg(level)
  stage <- .scf_stage(x, "drug", "DrugResult")
  if (level == "celltype") stage$celltype_results else stage$aggregate_results
}

#' Extract meta-analysis results
#'
#' @param x A MetaResult or AnalysisResult object.
#' @param celltype Optional cell types to select.
#'
#' @return A named list of per-cell-type Meta result bundles.
#' @export
get_meta <- function(x, celltype = NULL) {
  stage <- .scf_stage(x, "meta", "MetaResult")
  .scf_select_named(stage$celltype_results, celltype, "cell type")
}

.scf_stage <- function(x, field, class_name) {
  if (inherits(x, "AnalysisResult")) {
    value <- x[[field]]
    if (is.null(value)) .scf_stop("AnalysisResult does not contain the `", field, "` stage.")
    return(value)
  }
  if (!inherits(x, class_name)) {
    .scf_stop("`x` must be a ", class_name, " or AnalysisResult object.")
  }
  x
}

.scf_select_named <- function(x, selected, label) {
  if (is.null(selected)) return(x)
  selected <- unique(as.character(selected))
  unknown <- setdiff(selected, names(x))
  if (length(unknown) > 0L) {
    .scf_stop("Unknown ", label, "(s): ", paste(unknown, collapse = ", "), ".")
  }
  x[selected]
}
