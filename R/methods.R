#' Print a scFactorial result object
#'
#' @param x A scFactorial result object.
#' @param ... Additional arguments, currently unused.
#'
#' @return `x`, invisibly.
#' @export
print.scFactorialResult <- function(x, ...) {
  .scf_validate_common(x)
  object_class <- class(x)[[1L]]
  cat("<", object_class, ">\n", sep = "")
  cat("Status: ", x$status, "\n", sep = "")
  metrics <- .scf_object_metrics(x)
  if (length(metrics) > 0L) {
    for (metric in names(metrics)) {
      cat(metric, ": ", metrics[[metric]], "\n", sep = "")
    }
  }
  if (nrow(x$messages) > 0L) {
    counts <- table(factor(x$messages$level, levels = c("INFO", "WARNING", "ERROR")))
    cat(
      "Messages: ", counts[["INFO"]], " info, ", counts[["WARNING"]],
      " warning, ", counts[["ERROR"]], " error\n",
      sep = ""
    )
  }
  invisible(x)
}

#' Summarize a scFactorial result object
#'
#' @param object A scFactorial result object.
#' @param ... Additional arguments, currently unused.
#'
#' @return A compact `summary.scFactorialResult` list.
#' @exportS3Method summary scFactorialResult
summary.scFactorialResult <- function(object, ...) {
  .scf_validate_common(object)
  structure(
    list(
      class = class(object)[[1L]],
      status = object$status,
      schema_version = object$schema_version,
      metrics = .scf_object_metrics(object),
      parameters = object$parameters,
      message_counts = as.list(table(factor(
        object$messages$level,
        levels = c("INFO", "WARNING", "ERROR")
      )))
    ),
    class = "summary.scFactorialResult"
  )
}

#' @export
print.summary.scFactorialResult <- function(x, ...) {
  cat("Summary of ", x$class, "\n", sep = "")
  cat("Status: ", x$status, "\n", sep = "")
  cat("Schema: ", x$schema_version, "\n", sep = "")
  if (length(x$metrics) > 0L) {
    for (metric in names(x$metrics)) {
      cat(metric, ": ", x$metrics[[metric]], "\n", sep = "")
    }
  }
  invisible(x)
}

#' Convert a DesignSummary to a data frame
#'
#' @param x A DesignSummary object.
#' @param row.names Ignored.
#' @param optional Ignored.
#' @param ... Additional arguments, currently unused.
#'
#' @return The design table.
#' @export
as.data.frame.DesignSummary <- function(x, row.names = NULL, optional = FALSE, ...) {
  validate_design_summary(x)
  x$design_table
}

#' Convert a PseudoBulk object to a data frame
#'
#' @param x A PseudoBulk object.
#' @param row.names Ignored.
#' @param optional Ignored.
#' @param ... Additional arguments, currently unused.
#'
#' @return The cell-type QC table.
#' @export
as.data.frame.PseudoBulk <- function(x, row.names = NULL, optional = FALSE, ...) {
  validate_pseudobulk(x)
  x$celltype_qc
}

#' Convert interaction results to a data frame
#'
#' @param x An InteractionResult object.
#' @param row.names Ignored.
#' @param optional Ignored.
#' @param effect One of `interaction`, `main_a`, or `main_b`.
#' @param celltype Optional character vector of cell types. The default returns
#'   all successful cell types.
#' @param ... Additional arguments, currently unused.
#'
#' @return A combined interaction-effect table with a `celltype` column.
#' @export
as.data.frame.InteractionResult <- function(
    x,
    row.names = NULL,
    optional = FALSE,
    effect = c("interaction", "main_a", "main_b"),
    celltype = NULL,
    ...) {
  validate_interaction_result(x)
  effect <- match.arg(effect)
  selected <- celltype %||% x$successful_celltypes
  unknown <- setdiff(selected, x$successful_celltypes)
  if (length(unknown) > 0L) {
    .scf_stop("Unknown or unsuccessful cell type(s): ", paste(unknown, collapse = ", "), ".")
  }
  tables <- lapply(selected, function(name) x$celltype_results[[name]]$effects[[effect]])
  names(tables) <- selected
  .scf_bind_named_tables(tables, "celltype")
}

#' Convert abundance interaction results to a data frame
#'
#' @param x An AbundanceInteractionResult object.
#' @param row.names Ignored.
#' @param optional Ignored.
#' @param sensitivity Return alternate-transformation results.
#' @param ... Additional arguments, currently unused.
#' @return The primary or sensitivity effects table.
#' @export
as.data.frame.AbundanceInteractionResult <- function(
    x, row.names = NULL, optional = FALSE, sensitivity = FALSE, ...) {
  get_abundance_effects(x, sensitivity = sensitivity)
}

#' Convert enrichment results to a data frame
#'
#' @param x An EnrichmentResult object.
#' @param row.names Ignored.
#' @param optional Ignored.
#' @param celltype Optional character vector of cell types.
#' @param ... Additional arguments, currently unused.
#'
#' @return A combined enrichment table with a `celltype` column.
#' @export
as.data.frame.EnrichmentResult <- function(
    x,
    row.names = NULL,
    optional = FALSE,
    celltype = NULL,
    ...) {
  validate_enrichment_result(x)
  selected <- celltype %||% names(x$results)
  unknown <- setdiff(selected, names(x$results))
  if (length(unknown) > 0L) {
    .scf_stop("Unknown cell type(s): ", paste(unknown, collapse = ", "), ".")
  }
  .scf_bind_named_tables(x$results[selected], "celltype")
}

#' Convert drug-repositioning results to a data frame
#'
#' @param x A DrugResult object.
#' @param row.names Ignored.
#' @param optional Ignored.
#' @param level Return `celltype` or `aggregate` results.
#' @param ... Additional arguments, currently unused.
#'
#' @return The selected standardized drug result table.
#' @export
as.data.frame.DrugResult <- function(
    x,
    row.names = NULL,
    optional = FALSE,
    level = c("celltype", "aggregate"),
    ...) {
  validate_drug_result(x)
  level <- match.arg(level)
  if (level == "celltype") x$celltype_results else x$aggregate_results
}

#' Convert meta-analysis results to a data frame
#'
#' @param x A MetaResult object.
#' @param row.names Ignored.
#' @param optional Ignored.
#' @param celltype Optional character vector of cell types.
#' @param ... Additional arguments, currently unused.
#'
#' @return A combined meta-analysis table with a `celltype` column.
#' @export
as.data.frame.MetaResult <- function(
    x,
    row.names = NULL,
    optional = FALSE,
    celltype = NULL,
    ...) {
  validate_meta_result(x)
  selected <- celltype %||% names(x$celltype_results)
  unknown <- setdiff(selected, names(x$celltype_results))
  if (length(unknown) > 0L) {
    .scf_stop("Unknown cell type(s): ", paste(unknown, collapse = ", "), ".")
  }
  tables <- lapply(selected, function(name) x$celltype_results[[name]]$summary)
  names(tables) <- selected
  .scf_bind_named_tables(tables, "celltype")
}

.scf_object_metrics <- function(x) {
  if (inherits(x, "SampleDesignAudit")) {
    return(c(`Audit status` = x$audit_status, Samples = nrow(x$sample_data)))
  }
  if (inherits(x, "DesignSummary")) {
    return(c(
      Samples = nrow(x$sample_summary),
      `Cell types` = length(unique(x$cell_metadata$celltype)),
      Balanced = x$balanced
    ))
  }
  if (inherits(x, "PseudoBulk")) {
    return(c(
      `Retained cell types` = length(x$retained_celltypes),
      `Dropped cell types` = length(x$dropped_celltypes),
      Samples = nrow(x$sample_data)
    ))
  }
  if (inherits(x, "InteractionResult")) {
    return(c(
      Method = x$method,
      `Successful cell types` = length(x$successful_celltypes),
      Failures = nrow(x$failures)
    ))
  }
  if (inherits(x, "AbundanceInteractionResult")) {
    return(c(
      Transformation = x$parameters$transform,
      `Cell types` = nrow(x$effects),
      `Modelled cell types` = sum(x$effects$model_status != "STOP"),
      `Stopped cell types` = sum(x$effects$model_status == "STOP")
    ))
  }
  if (inherits(x, "ProgramScore")) return(c(Method = x$scoring_method, `Cell types` = length(x$raw_scores), Programs = length(unique(x$coverage$program_id))))
  if (inherits(x, "ProgramInteractionResult")) return(c(Method = x$scoring_method, `Cell types` = length(x$celltype_results), Effects = nrow(x$effects)))
  if (inherits(x, "ProgramMetaResult")) return(c(Method = x$method, Results = nrow(x$results), Failures = nrow(x$failures)))
  if (inherits(x, "EnrichmentResult")) {
    return(c(Method = x$method, `Cell types` = length(x$results), Failures = nrow(x$failures)))
  }
  if (inherits(x, "PathwayConcordanceResult")) {
    return(c(
      Studies = length(unique(x$study_results$study)),
      `Pathway strata` = nrow(x$pathway_summary),
      `Leading-edge comparisons` = nrow(x$leading_edge_overlap),
      Inference = "descriptive only"
    ))
  }
  if (inherits(x, "DrugResult")) {
    return(c(
      Method = x$method,
      `Cell-type hits` = nrow(x$celltype_results),
      `Aggregate hits` = nrow(x$aggregate_results)
    ))
  }
  if (inherits(x, "MetaResult")) {
    return(c(
      Method = x$method,
      Studies = length(x$study_ids),
      `Cell types` = length(x$celltype_results),
      Failures = nrow(x$failures)
    ))
  }
  if (inherits(x, "AnalysisResult")) {
    stages <- c("design", "pseudobulk", "interaction", "enrichment", "drug", "meta")
    completed <- stages[!vapply(x[stages], is.null, logical(1))]
    return(c(`Completed stages` = paste(completed, collapse = ", ")))
  }
  character()
}

.scf_bind_named_tables <- function(tables, id_column) {
  if (length(tables) == 0L) {
    return(data.frame())
  }
  output <- Map(
    function(table, identifier) {
      table[[id_column]] <- identifier
      table[c(id_column, setdiff(names(table), id_column))]
    },
    tables,
    names(tables)
  )
  dplyr::bind_rows(output)
}

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}
