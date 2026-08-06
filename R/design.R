#' Check a 2 x 2 factorial single-cell design
#'
#' @param seu A Seurat object.
#' @param sample_col Metadata column containing biological sample identifiers.
#' @param condition_col Metadata column containing the four treatment groups.
#' @param celltype_col Metadata column containing cell-type annotations.
#' @param condition_map Optional named character vector mapping observed values
#'   to `Control`, `ConditionA`, `ConditionB`, or `Combination`.
#' @param min_samples_per_condition Minimum independent samples per condition.
#' @param verbose Emit progress messages.
#'
#' @return A DesignSummary object.
#' @export
check_design <- function(
    seu,
    sample_col = "sample",
    condition_col = "condition",
    celltype_col = "celltype",
    condition_map = NULL,
    min_samples_per_condition = 3L,
    verbose = TRUE) {
  .scf_require_namespace("SeuratObject")
  if (!inherits(seu, "Seurat")) {
    .scf_stop("`seu` must be a Seurat object.")
  }
  .scf_assert_scalar(sample_col, "sample_col", "character")
  .scf_assert_scalar(condition_col, "condition_col", "character")
  .scf_assert_scalar(celltype_col, "celltype_col", "character")
  .scf_assert_scalar(min_samples_per_condition, "min_samples_per_condition", "numeric")
  .scf_assert_scalar(verbose, "verbose", "logical")
  if (min_samples_per_condition < 1 || min_samples_per_condition %% 1 != 0) {
    .scf_stop("`min_samples_per_condition` must be a positive integer.")
  }

  metadata <- seu[[]]
  .scf_assert_columns(
    metadata,
    c(sample_col, condition_col, celltype_col),
    "seu metadata"
  )
  cell_metadata <- data.frame(
    cell = rownames(metadata),
    sample = as.character(metadata[[sample_col]]),
    condition_input = as.character(metadata[[condition_col]]),
    celltype = as.character(metadata[[celltype_col]]),
    stringsAsFactors = FALSE
  )
  cell_metadata$condition <- .scf_map_conditions(
    cell_metadata$condition_input,
    condition_map
  )

  qc <- list()
  missing_metadata <- !stats::complete.cases(
    cell_metadata[c("sample", "condition_input", "celltype")]
  )
  empty_metadata <- is.na(cell_metadata$sample) | !nzchar(cell_metadata$sample) |
    is.na(cell_metadata$condition_input) | !nzchar(cell_metadata$condition_input) |
    is.na(cell_metadata$celltype) | !nzchar(cell_metadata$celltype)
  qc[["complete_metadata"]] <- .scf_qc_row(
    "complete_metadata",
    !any(missing_metadata | empty_metadata),
    "ERROR",
    sum(missing_metadata | empty_metadata),
    0,
    "Every cell must have sample, condition, and cell-type metadata."
  )
  unmapped <- unique(cell_metadata$condition_input[is.na(cell_metadata$condition)])
  qc[["condition_mapping"]] <- .scf_qc_row(
    "condition_mapping",
    length(unmapped) == 0L,
    "ERROR",
    if (length(unmapped) == 0L) "all mapped" else paste(unmapped, collapse = ", "),
    paste(.scf_condition_levels, collapse = ", "),
    "Condition values must map to the canonical four-group design."
  )

  valid_cells <- !is.na(cell_metadata$sample) & nzchar(cell_metadata$sample) &
    !is.na(cell_metadata$condition)
  sample_pairs <- unique(cell_metadata[valid_cells, c("sample", "condition")])
  sample_condition_counts <- table(sample_pairs$sample)
  conflicting_samples <- names(sample_condition_counts)[sample_condition_counts > 1L]
  qc[["sample_condition_unique"]] <- .scf_qc_row(
    "sample_condition_unique",
    length(conflicting_samples) == 0L,
    "ERROR",
    if (length(conflicting_samples) == 0L) "unique" else paste(conflicting_samples, collapse = ", "),
    "one condition per sample",
    "A biological sample cannot occur in multiple conditions."
  )

  group_counts <- vapply(
    .scf_condition_levels,
    function(group) length(unique(sample_pairs$sample[sample_pairs$condition == group])),
    integer(1)
  )
  groups_present <- names(group_counts)[group_counts > 0L]
  qc[["four_conditions"]] <- .scf_qc_row(
    "four_conditions",
    length(groups_present) == 4L,
    "ERROR",
    paste(groups_present, collapse = ", "),
    paste(.scf_condition_levels, collapse = ", "),
    "All four factorial conditions are required."
  )
  qc[["minimum_samples"]] <- .scf_qc_row(
    "minimum_samples",
    all(group_counts >= min_samples_per_condition),
    "ERROR",
    paste(paste(names(group_counts), group_counts, sep = "="), collapse = ", "),
    paste0(">=", min_samples_per_condition, " per condition"),
    "Every condition must contain enough independent biological samples."
  )
  balanced <- length(unique(group_counts)) == 1L
  qc[["balanced_design"]] <- .scf_qc_row(
    "balanced_design",
    balanced,
    "WARNING",
    paste(group_counts, collapse = ", "),
    "equal sample counts",
    "Unequal condition sizes are supported but the design is unbalanced."
  )
  sample_cell_total <- sum(group_counts)
  qc[["sample_summary_matches_cells"]] <- .scf_qc_row(
    "sample_summary_matches_cells",
    sample_cell_total == nrow(sample_pairs),
    "ERROR",
    sample_cell_total,
    nrow(sample_pairs),
    "Sample-condition summary must contain one row per unique biological sample."
  )
  qc <- dplyr::bind_rows(qc)

  nonconflicting <- !sample_pairs$sample %in% conflicting_samples
  sample_pairs <- sample_pairs[nonconflicting, , drop = FALSE]
  sample_cells <- table(factor(cell_metadata$sample, levels = sample_pairs$sample))
  sample_summary <- sample_pairs
  sample_summary$ConditionA <- sample_summary$condition %in% c("ConditionA", "Combination")
  sample_summary$ConditionB <- sample_summary$condition %in% c("ConditionB", "Combination")
  sample_summary$n_cells <- as.integer(sample_cells[sample_summary$sample])
  rownames(sample_summary) <- sample_summary$sample

  design_table <- data.frame(
    condition = .scf_condition_levels,
    ConditionA = c(FALSE, TRUE, FALSE, TRUE),
    ConditionB = c(FALSE, FALSE, TRUE, TRUE),
    n_samples = unname(group_counts),
    n_cells = vapply(
      .scf_condition_levels,
      function(group) sum(cell_metadata$condition == group, na.rm = TRUE),
      integer(1)
    ),
    stringsAsFactors = FALSE
  )
  complete_celltype <- !is.na(cell_metadata$celltype) & nzchar(cell_metadata$celltype) &
    !is.na(cell_metadata$condition) & !is.na(cell_metadata$sample)
  celltype_data <- cell_metadata[complete_celltype, , drop = FALSE]
  if (nrow(celltype_data) == 0L) {
    celltype_summary <- data.frame(
      celltype = character(), condition = character(),
      n_samples = integer(), n_cells = integer()
    )
  } else {
    cell_counts <- stats::aggregate(
      cell ~ celltype + condition,
      data = celltype_data,
      FUN = length
    )
    names(cell_counts)[names(cell_counts) == "cell"] <- "n_cells"
    sample_counts <- stats::aggregate(
      sample ~ celltype + condition,
      data = unique(celltype_data[c("celltype", "condition", "sample")]),
      FUN = function(value) length(unique(value))
    )
    names(sample_counts)[names(sample_counts) == "sample"] <- "n_samples"
    celltype_summary <- merge(
      sample_counts,
      cell_counts,
      by = c("celltype", "condition"),
      all = TRUE,
      sort = FALSE
    )
  }
  standardized_cells <- cell_metadata[c("cell", "sample", "condition", "celltype")]
  summarized_cell_total <- sum(design_table$n_cells)
  qc <- dplyr::bind_rows(
    qc,
    .scf_qc_row(
      "design_table_matches_cells",
      summarized_cell_total == sum(!is.na(cell_metadata$condition)),
      "ERROR",
      summarized_cell_total,
      sum(!is.na(cell_metadata$condition)),
      "Design-table cell totals must match the number of cells with mapped conditions."
    ),
    .scf_qc_row(
      "celltype_summary_matches_cells",
      sum(celltype_summary$n_cells, na.rm = TRUE) == sum(complete_celltype),
      "ERROR",
      sum(celltype_summary$n_cells, na.rm = TRUE),
      sum(complete_celltype),
      "Cell-type summary totals must match the number of fully annotated cells."
    ),
    .scf_qc_row(
      "sample_cells_match_annotations",
      sum(sample_summary$n_cells) == sum(!is.na(cell_metadata$sample) & nzchar(cell_metadata$sample)),
      "ERROR",
      sum(sample_summary$n_cells),
      sum(!is.na(cell_metadata$sample) & nzchar(cell_metadata$sample)),
      "Sample-level cell totals must match the number of cells with valid sample annotations."
    )
  )
  messages <- .scf_messages_from_qc(qc, "design")
  result <- .new_design_summary(
    design_table = design_table,
    sample_summary = sample_summary,
    celltype_summary = celltype_summary,
    cell_metadata = standardized_cells,
    qc = qc,
    balanced = balanced,
    parameters = list(
      sample_col = sample_col,
      condition_col = condition_col,
      celltype_col = celltype_col,
      condition_map = condition_map,
      min_samples_per_condition = as.integer(min_samples_per_condition)
    ),
    provenance = .scf_new_provenance(match.call()),
    messages = messages
  )
  if (verbose) {
    message(
      "Design check ", result$status, ": ", nrow(sample_summary),
      " samples across ", sum(group_counts > 0L), " condition(s)."
    )
  }
  result
}

.scf_condition_levels <- c("Control", "ConditionA", "ConditionB", "Combination")

.scf_map_conditions <- function(x, condition_map = NULL) {
  output <- rep(NA_character_, length(x))
  canonical <- !is.na(x) & x %in% .scf_condition_levels
  output[canonical] <- x[canonical]
  if (is.null(condition_map)) {
    return(output)
  }
  if (!is.character(condition_map) || is.null(names(condition_map)) ||
      any(!nzchar(names(condition_map))) || anyDuplicated(names(condition_map))) {
    .scf_stop("`condition_map` must be a uniquely named character vector.")
  }
  invalid <- setdiff(unname(condition_map), .scf_condition_levels)
  if (length(invalid) > 0L) {
    .scf_stop(
      "`condition_map` target(s) must be canonical; invalid: ",
      paste(unique(invalid), collapse = ", "), "."
    )
  }
  matched <- match(x, names(condition_map))
  use <- is.na(output) & !is.na(matched)
  output[use] <- unname(condition_map[matched[use]])
  output
}

.scf_qc_row <- function(check, passed, severity, observed, required, message) {
  data.frame(
    check = check,
    passed = isTRUE(passed),
    severity = severity,
    observed = as.character(observed),
    required = as.character(required),
    message = message,
    stringsAsFactors = FALSE
  )
}

.scf_messages_from_qc <- function(qc, stage) {
  rows <- qc[!qc$passed, , drop = FALSE]
  if (nrow(rows) == 0L) {
    return(NULL)
  }
  data.frame(
    level = rows$severity,
    stage = stage,
    item = rows$check,
    message = rows$message,
    stringsAsFactors = FALSE
  )
}
