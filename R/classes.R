.scf_schema_version <- "0.2.0"
.scf_status_levels <- c("PASS", "PARTIAL", "FAIL")
.scf_message_columns <- c("level", "stage", "item", "message")

.scf_effect_columns <- c(
  "gene", "base_mean", "log2_fold_change", "standard_error",
  "statistic", "p_value", "fdr"
)
.scf_enrichment_columns <- c(
  "pathway", "es", "nes", "p_value", "fdr", "pathway_size",
  "leading_edge"
)
.scf_meta_columns <- c(
  "gene", "consensus_effect", "standard_error", "ci_lower", "ci_upper",
  "statistic", "p_value", "fdr", "tau2", "i2", "h2", "qe",
  "qe_p_value", "n_studies", "direction_consistency"
)

.scf_empty_messages <- function() {
  data.frame(
    level = character(),
    stage = character(),
    item = character(),
    message = character(),
    stringsAsFactors = FALSE
  )
}

.scf_normalize_messages <- function(messages) {
  if (is.null(messages)) {
    return(.scf_empty_messages())
  }
  if (!is.data.frame(messages)) {
    .scf_stop("`messages` must be a data frame or NULL.")
  }
  .scf_assert_columns(messages, .scf_message_columns, "messages")
  output <- as.data.frame(messages[.scf_message_columns], stringsAsFactors = FALSE)
  output[] <- lapply(output, as.character)
  invalid_levels <- setdiff(unique(output$level), c("INFO", "WARNING", "ERROR"))
  if (length(invalid_levels) > 0L) {
    .scf_stop(
      "Unknown message level(s): ", paste(invalid_levels, collapse = ", "), "."
    )
  }
  output
}

.scf_new_provenance <- function(call = NULL) {
  package_version <- tryCatch(
    as.character(utils::packageVersion("scFactorial")),
    error = function(error) "0.1.0.9000"
  )
  list(
    package_version = package_version,
    created_at = as.POSIXct(Sys.time(), tz = "UTC"),
    call = call
  )
}

.scf_normalize_provenance <- function(provenance) {
  if (is.null(provenance)) {
    return(.scf_new_provenance())
  }
  if (!is.list(provenance)) {
    .scf_stop("`provenance` must be a list or NULL.")
  }
  required <- c("package_version", "created_at", "call")
  missing <- setdiff(required, names(provenance))
  if (length(missing) > 0L) {
    .scf_stop(
      "`provenance` is missing field(s): ", paste(missing, collapse = ", "), "."
    )
  }
  provenance
}

.scf_validate_parameters <- function(parameters) {
  if (!is.list(parameters) || (length(parameters) > 0L && is.null(names(parameters)))) {
    .scf_stop("`parameters` must be a named list.")
  }
  parameters
}

.scf_new_result <- function(
    class_name,
    fields,
    status,
    parameters = list(),
    provenance = NULL,
    messages = NULL) {
  if (!status %in% .scf_status_levels) {
    .scf_stop("Invalid result status: ", status, ".")
  }
  if (!is.list(fields) || is.null(names(fields)) || any(!nzchar(names(fields)))) {
    .scf_stop("Result fields must be a named list.")
  }
  common <- list(
    status = status,
    schema_version = .scf_schema_version,
    parameters = .scf_validate_parameters(parameters),
    provenance = .scf_normalize_provenance(provenance),
    messages = .scf_normalize_messages(messages)
  )
  duplicated <- intersect(names(fields), names(common))
  if (length(duplicated) > 0L) {
    .scf_stop("Common result field(s) supplied twice: ", paste(duplicated, collapse = ", "))
  }
  structure(c(fields, common), class = c(class_name, "scFactorialResult"))
}

.scf_require_fields <- function(x, fields, class_name) {
  missing <- setdiff(fields, names(x))
  if (length(missing) > 0L) {
    .scf_stop(
      "`", class_name, "` is missing field(s): ", paste(missing, collapse = ", "), "."
    )
  }
  invisible(x)
}

.scf_validate_data_frame <- function(x, name, columns = NULL) {
  if (!is.data.frame(x)) {
    .scf_stop("`", name, "` must be a data frame.")
  }
  if (!is.null(columns)) {
    .scf_assert_columns(x, columns, name)
  }
  invisible(x)
}

.scf_validate_common <- function(x) {
  if (!inherits(x, "scFactorialResult")) {
    .scf_stop("Object must inherit from `scFactorialResult`.")
  }
  .scf_require_fields(
    x,
    c("status", "schema_version", "parameters", "provenance", "messages"),
    class(x)[[1L]]
  )
  if (length(x$status) != 1L || !x$status %in% .scf_status_levels) {
    .scf_stop("Result object contains an invalid `status`.")
  }
  if (!identical(x$schema_version, .scf_schema_version)) {
    .scf_stop("Unsupported object schema version: ", x$schema_version, ".")
  }
  .scf_validate_parameters(x$parameters)
  .scf_normalize_provenance(x$provenance)
  .scf_normalize_messages(x$messages)
  invisible(x)
}

.scf_expect_status <- function(x, expected) {
  if (!identical(x$status, expected)) {
    .scf_stop(
      "Stored status `", x$status, "` is inconsistent with object content; expected `",
      expected, "`."
    )
  }
  invisible(x)
}

.scf_validate_named_tables <- function(x, name, columns) {
  if (!is.list(x) || (length(x) > 0L && (is.null(names(x)) || any(!nzchar(names(x)))))) {
    .scf_stop("`", name, "` must be a named list.")
  }
  for (item_name in names(x)) {
    .scf_validate_data_frame(x[[item_name]], paste0(name, "[[", item_name, "]]"), columns)
  }
  invisible(x)
}

.new_design_summary <- function(
    design_table,
    sample_summary,
    celltype_summary,
    cell_metadata,
    qc,
    balanced,
    parameters = list(),
    provenance = NULL,
    messages = NULL) {
  .scf_validate_data_frame(qc, "qc", c("check", "passed", "severity", "observed", "required", "message"))
  has_error <- any(!qc$passed & qc$severity == "ERROR", na.rm = TRUE)
  object <- .scf_new_result(
    "DesignSummary",
    list(
      design_table = design_table,
      sample_summary = sample_summary,
      celltype_summary = celltype_summary,
      cell_metadata = cell_metadata,
      qc = qc,
      balanced = balanced
    ),
    status = if (has_error) "FAIL" else "PASS",
    parameters = parameters,
    provenance = provenance,
    messages = messages
  )
  validate_design_summary(object)
}

validate_design_summary <- function(x) {
  .scf_validate_common(x)
  .scf_require_fields(
    x,
    c("design_table", "sample_summary", "celltype_summary", "cell_metadata", "qc", "balanced"),
    "DesignSummary"
  )
  .scf_validate_data_frame(x$design_table, "design_table")
  .scf_validate_data_frame(x$sample_summary, "sample_summary", c("sample", "condition", "ConditionA", "ConditionB", "n_cells"))
  .scf_validate_data_frame(x$celltype_summary, "celltype_summary", c("celltype", "condition", "n_samples", "n_cells"))
  .scf_validate_data_frame(x$cell_metadata, "cell_metadata", c("cell", "sample", "condition", "celltype"))
  .scf_validate_data_frame(x$qc, "qc", c("check", "passed", "severity", "observed", "required", "message"))
  if (!is.logical(x$balanced) || length(x$balanced) != 1L || is.na(x$balanced)) {
    .scf_stop("`balanced` must be one non-missing logical value.")
  }
  has_error <- any(!x$qc$passed & x$qc$severity == "ERROR", na.rm = TRUE)
  .scf_expect_status(x, if (has_error) "FAIL" else "PASS")
  invisible(x)
}

.new_pseudobulk <- function(
    counts,
    sample_data,
    celltype_sample_data = NULL,
    sample_qc = NULL,
    design_table,
    celltype_qc,
    aggregation,
    parameters = list(),
    provenance = NULL,
    messages = NULL) {
  if (!is.list(counts) || (length(counts) > 0L && (is.null(names(counts)) || any(!nzchar(names(counts)))))) {
    .scf_stop("`counts` must be a named list.")
  }
  retained <- names(counts)
  dropped <- as.character(celltype_qc$celltype[!celltype_qc$retained])
  status <- if (length(retained) == 0L) {
    "FAIL"
  } else if (length(dropped) > 0L) {
    "PARTIAL"
  } else {
    "PASS"
  }
  if (is.null(celltype_sample_data)) {
    celltype_sample_data <- lapply(counts, function(z) sample_data[match(colnames(z), sample_data$sample), , drop = FALSE])
  }
  if (is.null(sample_qc)) sample_qc <- data.frame()
  object <- .scf_new_result(
    "PseudoBulk",
    list(
      counts = counts,
      sample_data = sample_data,
      celltype_sample_data = celltype_sample_data,
      sample_qc = sample_qc,
      design_table = design_table,
      celltype_qc = celltype_qc,
      retained_celltypes = retained,
      dropped_celltypes = dropped,
      aggregation = aggregation
    ),
    status = status,
    parameters = parameters,
    provenance = provenance,
    messages = messages
  )
  validate_pseudobulk(object)
}

validate_pseudobulk <- function(x) {
  .scf_validate_common(x)
  .scf_require_fields(x, c("counts", "sample_data", "celltype_sample_data", "sample_qc", "design_table", "celltype_qc", "retained_celltypes", "dropped_celltypes", "aggregation"), "PseudoBulk")
  if (!is.list(x$counts) || (length(x$counts) > 0L && (is.null(names(x$counts)) || any(!nzchar(names(x$counts)))))) {
    .scf_stop("`counts` must be a named list.")
  }
  invalid_counts <- !vapply(x$counts, function(value) is.matrix(value) || inherits(value, "Matrix"), logical(1))
  if (any(invalid_counts)) {
    .scf_stop("Every `counts` element must be a matrix-like object.")
  }
  .scf_validate_data_frame(x$sample_data, "sample_data")
  if (!is.list(x$celltype_sample_data) || !identical(names(x$celltype_sample_data), names(x$counts))) {
    .scf_stop("`celltype_sample_data` must be named exactly like `counts`.")
  }
  for (celltype in names(x$counts)) {
    metadata <- x$celltype_sample_data[[celltype]]
    .scf_validate_data_frame(metadata, paste0("celltype_sample_data[[", celltype, "]]"), c("sample", "condition", "ConditionA", "ConditionB"))
    if (!identical(colnames(x$counts[[celltype]]), as.character(metadata$sample))) {
      .scf_stop("Count columns and cell-type sample metadata must have identical order for `", celltype, "`.")
    }
  }
  .scf_validate_data_frame(x$sample_qc, "sample_qc")
  .scf_validate_data_frame(x$design_table, "design_table")
  .scf_validate_data_frame(x$celltype_qc, "celltype_qc", c("celltype", "retained", "reason"))
  if (!is.list(x$aggregation)) {
    .scf_stop("`aggregation` must be a list.")
  }
  expected_status <- if (length(x$counts) == 0L) {
    "FAIL"
  } else if (length(x$dropped_celltypes) > 0L) {
    "PARTIAL"
  } else {
    "PASS"
  }
  .scf_expect_status(x, expected_status)
  invisible(x)
}

.new_interaction_result <- function(
    method,
    design_formula,
    sample_data,
    celltype_results,
    failures,
    pseudobulk_qc,
    parameters = list(),
    provenance = NULL,
    messages = NULL) {
  successes <- names(celltype_results)
  status <- .scf_status_from_counts(length(successes), nrow(failures))
  object <- .scf_new_result(
    "InteractionResult",
    list(
      method = method,
      design_formula = design_formula,
      sample_data = sample_data,
      celltype_results = celltype_results,
      successful_celltypes = successes,
      failures = failures,
      pseudobulk_qc = pseudobulk_qc
    ),
    status = status,
    parameters = parameters,
    provenance = provenance,
    messages = messages
  )
  validate_interaction_result(object)
}

validate_interaction_result <- function(x) {
  .scf_validate_common(x)
  .scf_require_fields(x, c("method", "design_formula", "sample_data", "celltype_results", "successful_celltypes", "failures", "pseudobulk_qc"), "InteractionResult")
  if (!is.character(x$method) || length(x$method) != 1L || !nzchar(x$method)) {
    .scf_stop("`method` must be one non-empty character value.")
  }
  if (!inherits(x$design_formula, "formula")) {
    .scf_stop("`design_formula` must be a formula.")
  }
  .scf_validate_data_frame(x$sample_data, "sample_data")
  .scf_validate_data_frame(x$failures, "failures", c("celltype", "stage", "error"))
  .scf_validate_data_frame(x$pseudobulk_qc, "pseudobulk_qc")
  if (!is.list(x$celltype_results) || (length(x$celltype_results) > 0L && is.null(names(x$celltype_results)))) {
    .scf_stop("`celltype_results` must be a named list.")
  }
  for (celltype in names(x$celltype_results)) {
    result <- x$celltype_results[[celltype]]
    .scf_require_fields(result, c("model", "transform", "coefficient_names", "effects"), paste0("celltype result `", celltype, "`"))
    if (is.null(result$model) || is.null(result$transform)) {
      .scf_stop("Cell-type models and transforms must not be NULL.")
    }
    .scf_validate_named_tables(result$effects, paste0("effects for ", celltype), .scf_effect_columns)
    if (!identical(sort(names(result$effects)), sort(c("main_a", "main_b", "interaction")))) {
      .scf_stop("Each cell type must contain main_a, main_b, and interaction effects.")
    }
  }
  if (!identical(x$successful_celltypes, names(x$celltype_results))) {
    .scf_stop("`successful_celltypes` must match names of `celltype_results`.")
  }
  .scf_expect_status(
    x,
    .scf_status_from_counts(length(x$celltype_results), nrow(x$failures))
  )
  invisible(x)
}

.new_abundance_interaction_result <- function(
    sample_proportions, effects, sensitivity, model_design, celltype_qc,
    sample_qc, parameters = list(), provenance = NULL, messages = NULL) {
  statuses <- effects$model_status
  status <- if (length(statuses) == 0L || all(statuses == "STOP")) {
    "FAIL"
  } else if (any(statuses == "STOP")) {
    "PARTIAL"
  } else {
    "PASS"
  }
  object <- .scf_new_result(
    "AbundanceInteractionResult",
    list(sample_proportions = sample_proportions, effects = effects,
         sensitivity = sensitivity, model_design = model_design,
         celltype_qc = celltype_qc, sample_qc = sample_qc),
    status = status, parameters = parameters, provenance = provenance,
    messages = messages
  )
  validate_abundance_interaction_result(object)
}

validate_abundance_interaction_result <- function(x) {
  .scf_validate_common(x)
  .scf_require_fields(x, c("sample_proportions", "effects", "sensitivity",
    "model_design", "celltype_qc", "sample_qc"), "AbundanceInteractionResult")
  .scf_validate_data_frame(x$sample_proportions, "sample_proportions",
    c("sample", "condition", "cell_type", "cell_count", "total_cells",
      "raw_proportion", "asin_proportion", "logit_proportion"))
  .scf_validate_data_frame(x$effects, "effects", .scf_abundance_effect_columns)
  .scf_validate_data_frame(x$sensitivity, "sensitivity", .scf_abundance_effect_columns)
  .scf_validate_data_frame(x$celltype_qc, "celltype_qc")
  .scf_validate_data_frame(x$sample_qc, "sample_qc")
  if (!is.matrix(x$model_design)) .scf_stop("`model_design` must be a matrix.")
  statuses <- x$effects$model_status
  expected <- if (!length(statuses) || all(statuses == "STOP")) "FAIL" else if (any(statuses == "STOP")) "PARTIAL" else "PASS"
  .scf_expect_status(x, expected)
  invisible(x)
}

.new_program_score <- function(expression, raw_scores, z_scores, coverage, sample_qc,
                               sample_data, scoring_method, failures = data.frame(),
                               parameters = list(), provenance = NULL, messages = NULL) {
  status <- .scf_status_from_counts(length(raw_scores), nrow(failures))
  object <- .scf_new_result("ProgramScore", list(
    expression = expression, raw_scores = raw_scores, z_scores = z_scores,
    coverage = coverage, sample_qc = sample_qc, sample_data = sample_data,
    scoring_method = scoring_method, failures = failures
  ), status, parameters, provenance, messages)
  validate_program_score(object)
}

validate_program_score <- function(x) {
  .scf_validate_common(x)
  .scf_require_fields(x, c("expression", "raw_scores", "z_scores", "coverage", "sample_qc", "sample_data", "scoring_method", "failures"), "ProgramScore")
  for (field in c("expression", "raw_scores", "z_scores", "sample_data")) if (!is.list(x[[field]])) .scf_stop("`", field, "` must be a list.")
  .scf_validate_data_frame(x$coverage, "coverage", c("celltype", "program_id", "original_size", "matched_size", "coverage", "status"))
  .scf_validate_data_frame(x$sample_qc, "sample_qc")
  .scf_validate_data_frame(x$failures, "failures")
  invisible(x)
}

.new_program_interaction <- function(scoring_method, inference_scale, celltype_results,
                                     effects, failures, score_source, parameters = list(), provenance = NULL) {
  object <- .scf_new_result("ProgramInteractionResult", list(
    scoring_method = scoring_method, inference_scale = inference_scale,
    celltype_results = celltype_results, effects = effects, failures = failures,
    score_source = score_source
  ), .scf_status_from_counts(length(celltype_results), nrow(failures)), parameters, provenance)
  validate_program_interaction_result(object)
}

validate_program_interaction_result <- function(x) {
  .scf_validate_common(x)
  .scf_require_fields(x, c("scoring_method", "inference_scale", "celltype_results", "effects", "failures", "score_source"), "ProgramInteractionResult")
  .scf_validate_data_frame(x$effects, "effects", c("celltype", "program_id", "effect", "standard_error", "p_value", "fdr"))
  .scf_validate_data_frame(x$failures, "failures")
  invisible(x)
}

.new_program_meta <- function(method, test, results, models, leave_one_out, failures,
                              parameters = list(), provenance = NULL) {
  object <- .scf_new_result("ProgramMetaResult", list(
    method = method, test = test, results = results, models = models,
    leave_one_out = leave_one_out, failures = failures
  ), .scf_status_from_counts(nrow(results), nrow(failures)), parameters, provenance)
  validate_program_meta_result(object)
}

validate_program_meta_result <- function(x) {
  .scf_validate_common(x)
  .scf_require_fields(x, c("method", "test", "results", "models", "leave_one_out", "failures"), "ProgramMetaResult")
  .scf_validate_data_frame(x$results, "results", c("celltype", "program_id", "scoring_method", "effect", "standard_error", "ci_lower", "ci_upper", "prediction_lower", "prediction_upper", "tau2", "i2", "q", "q_p_value", "direction_consistency", "n_studies", "p_value", "fdr"))
  invisible(x)
}

.new_enrichment_result <- function(
    method,
    source,
    results,
    ranked_statistics,
    gene_set_summary,
    failures,
    parameters = list(),
    provenance = NULL,
    messages = NULL) {
  status <- .scf_status_from_counts(length(results), nrow(failures))
  object <- .scf_new_result(
    "EnrichmentResult",
    list(
      method = method,
      source = source,
      results = results,
      ranked_statistics = ranked_statistics,
      gene_set_summary = gene_set_summary,
      failures = failures
    ),
    status = status,
    parameters = parameters,
    provenance = provenance,
    messages = messages
  )
  validate_enrichment_result(object)
}

validate_enrichment_result <- function(x) {
  .scf_validate_common(x)
  .scf_require_fields(x, c("method", "source", "results", "ranked_statistics", "gene_set_summary", "failures"), "EnrichmentResult")
  if (!is.list(x$source) || !is.list(x$ranked_statistics)) {
    .scf_stop("`source` and `ranked_statistics` must be lists.")
  }
  .scf_validate_named_tables(x$results, "results", .scf_enrichment_columns)
  .scf_validate_data_frame(x$gene_set_summary, "gene_set_summary", c("pathway", "pathway_size"))
  .scf_validate_data_frame(x$failures, "failures", c("celltype", "stage", "error"))
  .scf_expect_status(x, .scf_status_from_counts(length(x$results), nrow(x$failures)))
  invisible(x)
}

.new_pathway_concordance_result <- function(
    study_results,
    pathway_summary,
    leading_edge_overlap,
    parameters = list(),
    provenance = NULL,
    messages = NULL) {
  object <- .scf_new_result(
    "PathwayConcordanceResult",
    list(
      study_results = study_results,
      pathway_summary = pathway_summary,
      leading_edge_overlap = leading_edge_overlap
    ),
    status = if (nrow(pathway_summary) > 0L) "PASS" else "FAIL",
    parameters = parameters,
    provenance = provenance,
    messages = messages
  )
  validate_pathway_concordance_result(object)
}

validate_pathway_concordance_result <- function(x) {
  .scf_validate_common(x)
  .scf_require_fields(
    x,
    c("study_results", "pathway_summary", "leading_edge_overlap"),
    "PathwayConcordanceResult"
  )
  .scf_validate_data_frame(
    x$study_results,
    "study_results",
    c("study", "celltype", "pathway", "nes", "fdr", "leading_edge")
  )
  .scf_validate_data_frame(
    x$pathway_summary,
    "pathway_summary",
    c(
      "celltype", "pathway", "n_studies", "n_positive", "n_negative",
      "direction_consistency", "consensus_direction", "n_fdr_significant",
      "mean_nes_descriptive", "median_nes_descriptive", "inference_scope"
    )
  )
  .scf_validate_data_frame(
    x$leading_edge_overlap,
    "leading_edge_overlap",
    c(
      "celltype", "pathway", "study_a", "study_b",
      "leading_edge_size_a", "leading_edge_size_b", "n_shared", "jaccard",
      "overlap_coefficient", "shared_genes"
    )
  )
  if (nrow(x$pathway_summary) > 0L &&
      any(x$pathway_summary$inference_scope != "descriptive_only_no_nes_meta")) {
    .scf_stop("Pathway concordance must remain descriptive and must not meta-analyze NES.")
  }
  .scf_expect_status(x, if (nrow(x$pathway_summary) > 0L) "PASS" else "FAIL")
  invisible(x)
}

.new_drug_result <- function(
    method,
    celltype_results,
    aggregate_results,
    signature_summary,
    context,
    raw_results = NULL,
    failures,
    parameters = list(),
    provenance = NULL,
    messages = NULL) {
  n_success <- nrow(celltype_results) + nrow(aggregate_results)
  status <- .scf_status_from_counts(n_success, nrow(failures))
  object <- .scf_new_result(
    "DrugResult",
    list(
      method = method,
      celltype_results = celltype_results,
      aggregate_results = aggregate_results,
      signature_summary = signature_summary,
      context = context,
      raw_results = raw_results,
      failures = failures
    ),
    status = status,
    parameters = parameters,
    provenance = provenance,
    messages = messages
  )
  validate_drug_result(object)
}

validate_drug_result <- function(x) {
  .scf_validate_common(x)
  .scf_require_fields(x, c("method", "celltype_results", "aggregate_results", "signature_summary", "context", "raw_results", "failures"), "DrugResult")
  .scf_validate_data_frame(x$celltype_results, "celltype_results", c("drug", "drug_id", "cell_type", "tissue", "p_value", "fdr"))
  .scf_validate_data_frame(x$aggregate_results, "aggregate_results", c("drug", "tissue", "celltypes_used", "therapeutic_score", "p_value", "fdr"))
  .scf_validate_data_frame(x$signature_summary, "signature_summary")
  .scf_validate_data_frame(x$failures, "failures", c("celltype", "stage", "error"))
  if (!is.list(x$context)) {
    .scf_stop("`context` must be a list.")
  }
  .scf_expect_status(
    x,
    .scf_status_from_counts(
      nrow(x$celltype_results) + nrow(x$aggregate_results),
      nrow(x$failures)
    )
  )
  invisible(x)
}

.new_meta_result <- function(
    method,
    study_ids,
    celltype_availability,
    celltype_results,
    failures,
    parameters = list(),
    provenance = NULL,
    messages = NULL) {
  status <- .scf_status_from_counts(length(celltype_results), nrow(failures))
  object <- .scf_new_result(
    "MetaResult",
    list(
      method = method,
      study_ids = study_ids,
      celltype_availability = celltype_availability,
      celltype_results = celltype_results,
      failures = failures
    ),
    status = status,
    parameters = parameters,
    provenance = provenance,
    messages = messages
  )
  validate_meta_result(object)
}

validate_meta_result <- function(x) {
  .scf_validate_common(x)
  .scf_require_fields(x, c("method", "study_ids", "celltype_availability", "celltype_results", "failures"), "MetaResult")
  if (!is.character(x$study_ids) || length(unique(x$study_ids)) < 3L) {
    .scf_stop("`study_ids` must contain at least three unique studies.")
  }
  .scf_validate_data_frame(x$celltype_availability, "celltype_availability", c("celltype", "n_studies", "eligible"))
  .scf_validate_data_frame(x$failures, "failures", c("celltype", "stage", "error"))
  if (!is.list(x$celltype_results) || (length(x$celltype_results) > 0L && is.null(names(x$celltype_results)))) {
    .scf_stop("`celltype_results` must be a named list.")
  }
  for (celltype in names(x$celltype_results)) {
    result <- x$celltype_results[[celltype]]
    .scf_require_fields(result, c("summary", "models", "leave_one_out", "study_data"), paste0("meta celltype `", celltype, "`"))
    .scf_validate_data_frame(result$summary, paste0("summary for ", celltype), .scf_meta_columns)
    .scf_validate_data_frame(result$study_data, paste0("study_data for ", celltype), c("gene", "study", "effect", "standard_error"))
    if (!is.list(result$models) || !is.list(result$leave_one_out)) {
      .scf_stop("Meta models and leave-one-out results must be lists.")
    }
  }
  .scf_expect_status(
    x,
    .scf_status_from_counts(length(x$celltype_results), nrow(x$failures))
  )
  invisible(x)
}

.new_analysis_result <- function(
    design,
    pseudobulk = NULL,
    interaction = NULL,
    enrichment = NULL,
    drug = NULL,
    meta = NULL,
    parameters = list(),
    provenance = NULL,
    messages = NULL) {
  stages <- list(
    design = design,
    pseudobulk = pseudobulk,
    interaction = interaction,
    enrichment = enrichment,
    drug = drug,
    meta = meta
  )
  status <- .scf_analysis_status(stages)
  object <- .scf_new_result(
    "AnalysisResult",
    stages,
    status = status,
    parameters = parameters,
    provenance = provenance,
    messages = messages
  )
  validate_analysis_result(object)
}

validate_analysis_result <- function(x) {
  .scf_validate_common(x)
  .scf_require_fields(x, c("design", "pseudobulk", "interaction", "enrichment", "drug", "meta"), "AnalysisResult")
  if (!inherits(x$design, "DesignSummary")) {
    .scf_stop("`design` must be a DesignSummary object.")
  }
  expected_classes <- c(
    pseudobulk = "PseudoBulk",
    interaction = "InteractionResult",
    enrichment = "EnrichmentResult",
    drug = "DrugResult",
    meta = "MetaResult"
  )
  for (field in names(expected_classes)) {
    value <- x[[field]]
    if (!is.null(value) && !inherits(value, expected_classes[[field]])) {
      .scf_stop("`", field, "` must be NULL or a ", expected_classes[[field]], " object.")
    }
  }
  if (x$design$status != "FAIL" && is.null(x$pseudobulk)) {
    .scf_stop("A passing design requires a pseudobulk stage.")
  }
  if (!is.null(x$pseudobulk) && x$pseudobulk$status != "FAIL" &&
      is.null(x$interaction)) {
    .scf_stop("A non-failing pseudobulk stage requires an interaction stage.")
  }
  stages <- x[c("design", "pseudobulk", "interaction", "enrichment", "drug", "meta")]
  .scf_expect_status(x, .scf_analysis_status(stages))
  invisible(x)
}

.scf_status_from_counts <- function(n_success, n_failure) {
  if (n_success == 0L) {
    "FAIL"
  } else if (n_failure > 0L) {
    "PARTIAL"
  } else {
    "PASS"
  }
}

.scf_analysis_status <- function(stages) {
  if (!inherits(stages$design, "DesignSummary")) {
    .scf_stop("`design` must be a DesignSummary object.")
  }
  if (stages$design$status == "FAIL") {
    return("FAIL")
  }
  if (is.null(stages$pseudobulk)) {
    .scf_stop("A passing design requires a pseudobulk stage.")
  }
  if (stages$pseudobulk$status == "FAIL") {
    return("FAIL")
  }
  if (is.null(stages$interaction)) {
    .scf_stop("A non-failing pseudobulk stage requires an interaction stage.")
  }
  required_status <- c(stages$pseudobulk$status, stages$interaction$status)
  if (any(required_status == "FAIL")) {
    return("FAIL")
  }
  executed <- stages[!vapply(stages, is.null, logical(1))]
  executed_status <- vapply(executed, `[[`, character(1), "status")
  if (any(executed_status %in% c("PARTIAL", "FAIL"))) {
    return("PARTIAL")
  }
  "PASS"
}
