#' Audit an independent-sample factorial design
#'
#' This first version supports independent samples without batch adjustment.
#' A unique subject ID is not evidence of independence: callers must explicitly
#' declare independent sampling and record the source of that declaration.
#' Repeated subjects/pairs, marked shared controls or repeated measurements,
#' and multiple batches are not supported. Missing batch labels are reported
#' as unassessed, never as batch-adjusted or proven unconfounded.
#'
#' @param sample_data One row per biological sample.
#' @param sample_col Sample identifier column.
#' @param factor_a_col,factor_b_col Binary intervention columns (0/1 or logical).
#' @param subject_col Optional subject identifier column. A missing column is
#'   allowed only with an explicit independence declaration.
#' @param batch_col Optional batch column. Conventional `batch` and `batch_id`
#'   columns are also checked if present.
#' @param n_cells_col Optional number of aggregated cells per sample.
#' @param independent_samples Explicit declaration of independent biological
#'   sampling. Defaults to FALSE, which produces STOP.
#' @param independence_source Nonempty description of the declaration source.
#' @param min_cells_per_sample Cell eligibility threshold, if counts are known.
#' @param min_samples_per_condition Project-specific PASS threshold (at least 3).
#'   Four groups with at least two samples but below this threshold are exploratory.
#' @param celltype Label used in the audit table.
#' @param verbose Emit a short audit summary.
#' @return A `SampleDesignAudit` with `audit_status` PASS, EXPLORATORY, or STOP,
#'   a one-row `audit` table, canonical `sample_data`, `sample_qc`, and checks.
#'   Common object statuses remain PASS, PARTIAL, and FAIL respectively.
#' @export
audit_sample_design <- function(
    sample_data, sample_col = "sample_id", factor_a_col = "factor_A",
    factor_b_col = "factor_B", subject_col = "subject_id", batch_col = "batch",
    n_cells_col = "n_cells", independent_samples = FALSE,
    independence_source = NULL, min_cells_per_sample = 50L,
    min_samples_per_condition = 3L, celltype = "celltype", verbose = TRUE) {
  .scf_validate_data_frame(sample_data, "sample_data")
  for (nm in c("sample_col", "factor_a_col", "factor_b_col", "subject_col",
               "batch_col", "n_cells_col", "celltype")) {
    .scf_assert_scalar(get(nm), nm, "character")
    if (!nzchar(get(nm))) .scf_stop("Column names and `celltype` must be nonempty.")
  }
  if (anyDuplicated(c(sample_col, factor_a_col, factor_b_col)))
    .scf_stop("Sample and factor columns must be distinct.")
  if (anyDuplicated(names(sample_data))) .scf_stop("Metadata column names must be unique.")
  .scf_assert_columns(sample_data, c(sample_col, factor_a_col, factor_b_col), "sample_data")
  .scf_assert_scalar(independent_samples, "independent_samples", "logical")
  .scf_assert_scalar(verbose, "verbose", "logical")
  for (nm in c("min_cells_per_sample", "min_samples_per_condition")) {
    value <- get(nm); .scf_assert_scalar(value, nm, "numeric")
    if (!is.finite(value) || value %% 1 != 0 || value < 0)
      .scf_stop("`", nm, "` must be a nonnegative finite integer.")
  }
  if (min_samples_per_condition < 3L)
    .scf_stop("`min_samples_per_condition` must be at least 3; two replicates are exploratory.")
  source_ok <- is.character(independence_source) && length(independence_source) == 1L &&
    !is.na(independence_source) && nzchar(trimws(independence_source))
  md <- as.data.frame(sample_data, stringsAsFactors = FALSE)
  if ("sample" %in% names(sample_data) && sample_col != "sample" &&
      !identical(as.character(sample_data$sample), as.character(sample_data[[sample_col]])))
    .scf_stop("Existing `sample` conflicts with the selected sample identifier column.")
  md$sample <- as.character(sample_data[[sample_col]])
  a <- .scf_binary_input(sample_data[[factor_a_col]], factor_a_col)
  b <- .scf_binary_input(sample_data[[factor_b_col]], factor_b_col)
  condition <- .scf_condition_levels[1L + as.integer(a) + 2L * as.integer(b)]
  # Do not silently overwrite conflicting pre-existing model columns.
  for (nm in c("ConditionA", "ConditionB")) if (nm %in% names(sample_data)) {
    expected <- if (nm == "ConditionA") a else b
    if (!identical(.scf_binary_input(sample_data[[nm]], nm), expected))
      .scf_stop("Existing `", nm, "` conflicts with the intervention columns.")
  }
  if ("condition" %in% names(sample_data) &&
      !identical(as.character(sample_data$condition), condition))
    .scf_stop("Existing `condition` must agree with the canonical factorial encoding.")
  md$ConditionA <- a; md$ConditionB <- b; md$condition <- condition
  qc <- list()
  add <- function(check, passed, severity, observed, required, message) {
    qc[[length(qc) + 1L]] <<- .scf_qc_row(check, passed, severity, observed, required, message)
  }
  valid_ids <- !anyNA(md$sample) && all(nzchar(trimws(md$sample))) &&
    !anyDuplicated(md$sample)
  add("unique_sample_ids", valid_ids, "ERROR", nrow(md), "unique nonempty IDs",
      "Sample identifiers must be complete and unique within a cell type.")
  add("independent_sampling", independent_samples && source_ok, "ERROR",
      if (source_ok) independence_source else "not declared", "declaration and source",
      "Independent biological sampling must be explicitly declared with its source.")
  for (nm in unique(c(subject_col, "subject_id", "pair_id"))) if (nm %in% names(md)) {
    ids <- as.character(md[[nm]])
    complete <- !anyNA(ids) && all(nzchar(trimws(ids)))
    add(paste0("independent_", nm), complete && !anyDuplicated(ids), "ERROR",
        if (complete) sum(duplicated(ids)) else "incomplete", "complete unique IDs",
        paste0("Repeated or incomplete `", nm, "` IDs require unsupported correlated-sample handling."))
  }
  for (nm in intersect(c("repeated_measure", "shared_control"), names(md))) {
    marked <- .scf_binary_input(md[[nm]], nm)
    add(nm, !any(marked), "ERROR", sum(marked), "none",
        paste0("This independent-sample interface does not support `", nm, "`."))
  }
  batch_columns <- intersect(unique(c(batch_col, "batch", "batch_id")), names(md))
  if (!length(batch_columns)) {
    add("batch_assessment", FALSE, "WARNING", "not supplied", "batch labels",
        "Batch was not assessed or adjusted; absence of a column does not establish absence of confounding.")
  }
  for (nm in batch_columns) {
    batches <- as.character(md[[nm]])
    complete <- !anyNA(batches) && all(nzchar(trimws(batches)))
    n_batch <- length(unique(batches))
    label <- if (!complete) "batch_labels_incomplete" else if (n_batch > 1L) {
      design <- stats::model.matrix(~ a * b + factor(batches))
      if (qr(design)$rank < ncol(design)) "batch_condition_confounded" else "batch_adjustment_unsupported"
    } else "single_batch"
    add(paste0("batch_", nm), complete && n_batch == 1L, "ERROR", label, "one batch",
        "Multiple batches require an adjusted model, which this version does not fit; incomplete labels cannot rule out confounding.")
  }
  known_cells <- n_cells_col %in% names(md)
  if (known_cells) {
    cells <- md[[n_cells_col]]
    if (!is.numeric(cells) || any(!is.finite(cells)) || any(cells < 0 | cells %% 1 != 0))
      .scf_stop("`", n_cells_col, "` must contain nonnegative finite integer cell counts.")
    md$n_cells <- as.numeric(cells)
    eligible <- cells >= min_cells_per_sample
  } else {
    md$n_cells <- rep(NA_real_, nrow(md)); eligible <- rep(TRUE, nrow(md))
    add("cell_count_assessment", FALSE, "WARNING", "not supplied", "cell counts",
        "Cell-count eligibility was not assessed; supplied matrices are used without cell-count filtering.")
  }
  n <- table(factor(condition[eligible], levels = .scf_condition_levels))
  model <- cbind(intercept = rep(1, nrow(md)), a = as.integer(a),
    b = as.integer(b), interaction = as.integer(a & b))[eligible, , drop = FALSE]
  rank <- if (nrow(model)) qr(model)$rank else 0L
  df <- nrow(model) - rank
  add("four_groups", all(n > 0L), "ERROR", paste(n, collapse = "/"), "four groups",
      "All four conditions must remain after cell-count filtering.")
  add("minimum_replication", all(n >= 2L), "ERROR", paste(n, collapse = "/"), ">=2 per group",
      "Fewer than two eligible biological samples in any group prohibits inference.")
  add("model_estimable", rank == 4L && df > 0L, "ERROR", paste(rank, df, sep = "/"), "rank4/df>0",
      "The factorial design must have full rank and positive residual degrees of freedom.")
  add("primary_replication", all(n >= min_samples_per_condition), "WARNING", paste(n, collapse = "/"),
      paste0(">=", min_samples_per_condition, " per group"), "Results below the project PASS threshold are exploratory.")
  checks <- dplyr::bind_rows(qc)
  status <- if (any(!checks$passed & checks$severity == "ERROR")) "STOP" else if (
    any(n < min_samples_per_condition)) "EXPLORATORY" else "PASS"
  failed <- checks$check[!checks$passed & checks$severity == "ERROR"]
  reason <- if (status == "STOP") paste(failed, collapse = ";") else if (
    status == "EXPLORATORY") "below_primary_replication_threshold" else "eligible_independent_2x2"
  audit <- data.frame(celltype = celltype, audit_status = status, reason = reason,
    n_control = unname(n[1]), n_condition_a = unname(n[2]), n_condition_b = unname(n[3]),
    n_combination = unname(n[4]), design_rank = rank, residual_df = df,
    n_input_samples = nrow(md), n_eligible_samples = sum(eligible),
    cell_count_qc = if (known_cells) "assessed" else "not_assessed",
    batch_qc = if (!length(batch_columns)) "not_assessed" else "labels_checked_unadjusted",
    independence_source = if (source_ok) independence_source else NA_character_, stringsAsFactors = FALSE)
  sample_qc <- data.frame(celltype = rep(celltype, nrow(md)), sample = md$sample, condition,
    n_cells = md$n_cells, eligible = eligible,
    reason = ifelse(eligible, NA_character_, "min_cells_per_sample"), stringsAsFactors = FALSE)
  result <- .scf_new_result("SampleDesignAudit",
    list(audit_status = status, audit = audit, sample_data = md, sample_qc = sample_qc, qc = checks),
    status = c(PASS = "PASS", EXPLORATORY = "PARTIAL", STOP = "FAIL")[[status]],
    parameters = list(min_cells_per_sample = min_cells_per_sample,
      min_samples_per_condition = min_samples_per_condition, independent_samples = independent_samples,
      independence_source = independence_source), provenance = .scf_new_provenance(match.call()),
    messages = .scf_messages_from_qc(checks, "sample_design"))
  .scf_validate_sample_audit(result)
  if (verbose) message(celltype, ": ", status, " (", paste(n, collapse = "/"), ").")
  result
}

.scf_binary_input <- function(x, name) {
  value <- as.character(x)
  if (anyNA(value) || any(!value %in% c("0", "1", "FALSE", "TRUE")))
    .scf_stop("`", name, "` must contain only 0/1 or FALSE/TRUE, without missing values.")
  value %in% c("1", "TRUE")
}

.scf_validate_sample_audit <- function(x) {
  .scf_validate_common(x)
  .scf_require_fields(x, c("audit_status", "audit", "sample_data", "sample_qc", "qc"), "SampleDesignAudit")
  if (length(x$audit_status) != 1L || !x$audit_status %in% c("PASS", "EXPLORATORY", "STOP"))
    .scf_stop("Invalid sample audit status.")
  .scf_validate_data_frame(x$audit, "audit", c("celltype", "audit_status", "reason"))
  if (nrow(x$audit) != 1L || !identical(x$audit$audit_status, x$audit_status))
    .scf_stop("Sample audit table and status disagree.")
  .scf_expect_status(x, c(PASS = "PASS", EXPLORATORY = "PARTIAL", STOP = "FAIL")[[x$audit_status]])
  invisible(x)
}

#' Construct audited pseudobulk input from count matrices
#'
#' No single-cell object is required. Counts must be raw, finite, nonnegative
#' integers; normalized/fractional counts are not rounded into valid input.
#' Metadata and matrix sample IDs must match exactly (order is aligned).
#' STOP strata are excluded; exploratory strata are excluded unless explicitly
#' enabled. See [audit_sample_design()] for this version's design restrictions.
#'
#' @param counts A gene-by-sample matrix (including sparse Matrix), or a uniquely
#'   named list of such matrices. Each matrix needs unique gene/sample names.
#' @param sample_data A sample table, or a named list of tables matching `counts`.
#'   A common table can be used only when all matrices have the same sample IDs.
#' @param celltype Name assigned to a single matrix.
#' @param include_exploratory Explicitly admit EXPLORATORY strata to analysis.
#' @param ... Arguments to [audit_sample_design()], including column mappings,
#'   independent_samples, independence_source, cell/replicate thresholds.
#' @return A `PseudoBulk` accepted by [fit_interaction()] and [score_programs()].
#'   `design_audit` and `design_checks` retain all strata, including STOP.
#' @export
pseudobulk_from_matrix <- function(counts, sample_data, celltype = "celltype",
                                   include_exploratory = FALSE, ...) {
  .scf_assert_scalar(include_exploratory, "include_exploratory", "logical")
  .scf_assert_scalar(celltype, "celltype", "character")
  if (!nzchar(celltype)) .scf_stop("`celltype` must be nonempty.")
  if (is.matrix(counts) || inherits(counts, "Matrix")) counts <- stats::setNames(list(counts), celltype)
  .scf_assert_named_list(counts, "counts")
  if (!length(counts) || anyNA(names(counts)) || anyDuplicated(names(counts)))
    .scf_stop("`counts` must have nonempty unique cell-type names.")
  if (is.data.frame(sample_data)) sample_data <- stats::setNames(rep(list(sample_data), length(counts)), names(counts))
  .scf_assert_named_list(sample_data, "sample_data")
  if (anyDuplicated(names(sample_data)) || !setequal(names(sample_data), names(counts)))
    .scf_stop("Sample table list names must match count matrix list names exactly.")
  opts <- list(...)
  if ("celltype" %in% names(opts)) .scf_stop("Supply `celltype` directly, not via audit arguments.")
  retained_counts <- retained_md <- audits <- checks <- qc <- sample_qc <- messages <- all_md <- list()
  for (ct in names(counts)) {
    mat <- counts[[ct]]
    .scf_validate_raw_matrix(mat)
    audit <- do.call(audit_sample_design, c(list(sample_data = sample_data[[ct]], celltype = ct), opts))
    md <- audit$sample_data
    if (anyNA(md$sample) || any(!nzchar(trimws(md$sample))) || anyDuplicated(md$sample))
      .scf_stop("Metadata sample IDs must be unique and nonempty for `", ct, "`.")
    if (!setequal(colnames(mat), md$sample))
      .scf_stop("Matrix and metadata sample IDs must match exactly for `", ct, "`.")
    md <- md[match(colnames(mat), md$sample), , drop = FALSE]
    eligible <- audit$sample_qc$eligible[match(colnames(mat), audit$sample_qc$sample)]
    admitted <- audit$audit_status == "PASS" || (include_exploratory && audit$audit_status == "EXPLORATORY")
    reason <- if (audit$audit_status == "EXPLORATORY" && !include_exploratory)
      "exploratory_not_enabled" else if (!admitted) audit$audit$reason else NA_character_
    if (admitted && any(Matrix::colSums(mat[, eligible, drop = FALSE]) <= 0))
      .scf_stop("Eligible samples must have positive count library sizes for `", ct, "`.")
    if (admitted) {
      retained_counts[[ct]] <- mat[, eligible, drop = FALSE]
      retained_md[[ct]] <- md[eligible, , drop = FALSE]
    }
    audits[[ct]] <- audit$audit; checks[[ct]] <- audit$qc
    qc[[ct]] <- cbind(audit$audit, retained = admitted)
    qc[[ct]]$reason <- reason
    sample_qc[[ct]] <- audit$sample_qc
    sample_qc[[ct]]$retained <- audit$sample_qc$eligible & admitted
    if (!admitted) sample_qc[[ct]]$reason[audit$sample_qc$eligible] <- reason
    messages[[ct]] <- audit$messages
    all_md[[ct]] <- md
  }
  # Shared IDs across cell types must describe the same biological treatment.
  shared <- dplyr::bind_rows(lapply(all_md, function(md) md[c("sample", "condition", "ConditionA", "ConditionB")]))
  shared <- unique(shared)
  if (anyDuplicated(shared$sample)) .scf_stop("Sample treatment assignments conflict across cell types.")
  rownames(shared) <- NULL
  groups <- data.frame(condition = .scf_condition_levels,
    ConditionA = c(FALSE, TRUE, FALSE, TRUE), ConditionB = c(FALSE, FALSE, TRUE, TRUE),
    n_samples = as.integer(table(factor(shared$condition, levels = .scf_condition_levels))))
  object <- .new_pseudobulk(counts = retained_counts, sample_data = shared,
    celltype_sample_data = retained_md, sample_qc = dplyr::bind_rows(sample_qc),
    design_table = groups, celltype_qc = dplyr::bind_rows(qc),
    aggregation = list(method = "external_raw_counts", cell_count_qc = "see design_audit"),
    parameters = list(input_type = "matrix", include_exploratory = include_exploratory, audit_arguments = opts),
    provenance = .scf_new_provenance(match.call()), messages = dplyr::bind_rows(messages))
  object$design_audit <- dplyr::bind_rows(audits)
  object$design_checks <- checks
  object
}

.scf_validate_raw_matrix <- function(mat) {
  if ((!is.matrix(mat) && !inherits(mat, "Matrix")) || any(dim(mat) == 0L))
    .scf_stop("Each count matrix must be a nonempty gene-by-sample matrix.")
  for (ids in list(rownames(mat), colnames(mat))) {
    if (is.null(ids) || anyNA(ids) || any(!nzchar(trimws(ids))) || anyDuplicated(ids))
      .scf_stop("Count matrices require unique, nonempty gene and sample names.")
  }
  values <- if (inherits(mat, "sparseMatrix") && "x" %in% methods::slotNames(mat)) mat@x else as.vector(mat)
  if (!is.numeric(values) || any(!is.finite(values)) || any(values < 0 | values %% 1 != 0))
    .scf_stop("Count matrices must contain finite, nonnegative raw integer counts; fractional values are not rounded.")
  invisible(mat)
}

#' Convert sample-design audits to a table
#' @param x A `SampleDesignAudit`.
#' @param row.names,optional Ignored.
#' @param ... Unused.
#' @return The one-row audit summary.
#' @export
as.data.frame.SampleDesignAudit <- function(x, row.names = NULL, optional = FALSE, ...) {
  .scf_validate_sample_audit(x)
  x$audit
}
