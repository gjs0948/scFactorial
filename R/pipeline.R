#' Run the single-study scFactorial workflow
#'
#' @param seu A Seurat object.
#' @param sample_col,condition_col,celltype_col Metadata column names.
#' @param condition_map Optional mapping to the four canonical conditions.
#' @param min_samples_per_condition Minimum samples in each condition.
#' @param assay Assay containing raw counts.
#' @param min_cells_per_sample,min_total_cells Pseudobulk QC thresholds.
#' @param aggregation_method Pseudobulk aggregation method.
#' @param celltypes Optional cell types to analyze.
#' @param method Interaction model method.
#' @param min_count Gene count filter.
#' @param alpha DESeq2 significance level.
#' @param gene_sets Optional named gene-set list. If `NULL`, enrichment is not run.
#' @param enrichment_method Enrichment method.
#' @param enrichment_effect Effect used for enrichment ranking.
#' @param enrichment_ranking_statistic Single-study GSEA ranking statistic.
#'   `"auto"` uses the method-appropriate directional test statistic.
#' @param min_size,max_size Gene-set size limits.
#' @param fgsea_args Additional arguments passed to fgsea.
#' @param enrichment_seed Integer seed used by fgsea.
#' @param verbose Emit progress messages.
#'
#' @return An AnalysisResult. A failed design or pseudobulk stage is returned
#'   as a valid failed AnalysisResult without attempting downstream stages.
#' @export
run_scfactorial <- function(
    seu,
    sample_col = "sample",
    condition_col = "condition",
    celltype_col = "celltype",
    condition_map = NULL,
    min_samples_per_condition = 3L,
    assay = "RNA",
    min_cells_per_sample = 50L,
    min_total_cells = 150L,
    aggregation_method = "sum",
    celltypes = NULL,
    method = "DESeq2",
    min_count = 10L,
    alpha = 0.05,
    gene_sets = NULL,
    enrichment_method = "GSEA",
    enrichment_effect = "interaction",
    enrichment_ranking_statistic = "auto",
    min_size = 10L,
    max_size = 500L,
    fgsea_args = list(),
    enrichment_seed = 1L,
    verbose = TRUE) {
  pipeline_call <- match.call()
  design <- check_design(
    seu = seu,
    sample_col = sample_col,
    condition_col = condition_col,
    celltype_col = celltype_col,
    condition_map = condition_map,
    min_samples_per_condition = min_samples_per_condition,
    verbose = verbose
  )
  if (design$status == "FAIL") {
    if (verbose) message("Stopping after failed design validation.")
    return(.new_analysis_result(
      design = design,
      parameters = list(gene_sets_supplied = !is.null(gene_sets)),
      provenance = .scf_new_provenance(pipeline_call),
      messages = design$messages
    ))
  }
  pseudobulk <- make_pseudobulk(
    seu = seu,
    design = design,
    assay = assay,
    min_cells_per_sample = min_cells_per_sample,
    min_total_cells = min_total_cells,
    aggregation_method = aggregation_method,
    celltypes = celltypes,
    verbose = verbose
  )
  if (pseudobulk$status == "FAIL") {
    if (verbose) message("Stopping after failed pseudobulk aggregation.")
    return(.new_analysis_result(
      design = design,
      pseudobulk = pseudobulk,
      parameters = list(gene_sets_supplied = !is.null(gene_sets)),
      provenance = .scf_new_provenance(pipeline_call),
      messages = .scf_collect_stage_messages(list(design, pseudobulk))
    ))
  }
  interaction <- fit_interaction(
    pseudobulk = pseudobulk,
    method = method,
    min_count = min_count,
    alpha = alpha,
    verbose = verbose
  )
  enrichment <- NULL
  if (!is.null(gene_sets) && interaction$status != "FAIL") {
    enrichment <- run_enrichment(
      interaction,
      gene_sets = gene_sets,
      method = enrichment_method,
      effect = enrichment_effect,
      ranking_statistic = enrichment_ranking_statistic,
      min_size = min_size,
      max_size = max_size,
      fgsea_args = fgsea_args,
      seed = enrichment_seed,
      verbose = verbose
    )
  }
  stages <- list(design, pseudobulk, interaction, enrichment)
  .new_analysis_result(
    design = design,
    pseudobulk = pseudobulk,
    interaction = interaction,
    enrichment = enrichment,
    parameters = list(gene_sets_supplied = !is.null(gene_sets)),
    provenance = .scf_new_provenance(pipeline_call),
    messages = .scf_collect_stage_messages(stages)
  )
}

#' Add or replace an optional analysis stage
#'
#' @param analysis An AnalysisResult object.
#' @param stage An EnrichmentResult, DrugResult, or MetaResult object.
#' @param overwrite Allow replacement of an existing stage.
#'
#' @return An updated AnalysisResult.
#' @export
add_analysis_stage <- function(analysis, stage, overwrite = FALSE) {
  validate_analysis_result(analysis)
  .scf_assert_scalar(overwrite, "overwrite", "logical")
  stage_fields <- c(
    EnrichmentResult = "enrichment",
    DrugResult = "drug",
    MetaResult = "meta"
  )
  matched <- names(stage_fields)[vapply(
    names(stage_fields), function(class_name) inherits(stage, class_name), logical(1)
  )]
  if (length(matched) == 0L) {
    .scf_stop("`stage` must be an EnrichmentResult, DrugResult, or MetaResult object.")
  }
  .scf_validate_result(stage)
  field <- unname(stage_fields[[matched[[1L]]]])
  if (!is.null(analysis[[field]]) && !overwrite) {
    .scf_stop("AnalysisResult already contains `", field, "`; set `overwrite = TRUE` to replace it.")
  }
  analysis[[field]] <- stage
  analysis$status <- .scf_analysis_status(
    analysis[c("design", "pseudobulk", "interaction", "enrichment", "drug", "meta")]
  )
  analysis["messages"] <- list(.scf_collect_stage_messages(
    analysis[c("design", "pseudobulk", "interaction", "enrichment", "drug", "meta")]
  ))
  validate_analysis_result(analysis)
  analysis
}

.scf_collect_stage_messages <- function(stages) {
  stages <- stages[!vapply(stages, is.null, logical(1))]
  messages <- lapply(stages, `[[`, "messages")
  messages <- messages[vapply(messages, nrow, integer(1)) > 0L]
  if (length(messages) == 0L) return(NULL)
  dplyr::bind_rows(messages)
}
