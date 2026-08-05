#' Prepare metadata for a 2 x 2 factorial treatment design
#'
#' Validates cell-level metadata, maps treatment labels to the four canonical
#' groups, and creates sample-level `ICB` and `Partner` design variables.
#'
#' @param seu A Seurat object.
#' @param sample_col Metadata column containing biological sample identifiers.
#' @param celltype_col Metadata column containing cell-type labels.
#' @param treatment_col Metadata column containing treatment labels. Canonical
#'   labels are `Control`, `ICB`, `Partner`, and `Combination`.
#' @param treatment_map Optional named character vector. Names are input labels
#'   and values are canonical treatment labels.
#' @param treatment_patterns Optional named character vector of regular
#'   expressions used for otherwise unmapped labels. Names must be canonical
#'   treatment labels. The default preserves the legacy sample-prefix mapping.
#'
#' @return A list with `cell_metadata` and one-row-per-sample `sample_metadata`.
#' @export
prepare_factorial_metadata <- function(
    seu,
    sample_col = "sample",
    celltype_col = "celltype",
    treatment_col = "treatment",
    treatment_map = NULL,
    treatment_patterns = c(
      Control = "^control",
      ICB = "^ICB",
      Partner = "^drug",
      Combination = "^comb"
    )) {
  .scf_require_namespace("SeuratObject")

  if (!inherits(seu, "Seurat")) {
    .scf_stop("`seu` must be a Seurat object.")
  }
  metadata <- seu[[]]
  .scf_assert_columns(
    metadata,
    c(sample_col, celltype_col, treatment_col),
    "seu metadata"
  )

  cell_metadata <- data.frame(
    cell = rownames(metadata),
    sample = as.character(metadata[[sample_col]]),
    celltype = as.character(metadata[[celltype_col]]),
    treatment_input = as.character(metadata[[treatment_col]]),
    stringsAsFactors = FALSE
  )
  incomplete <- !stats::complete.cases(cell_metadata)
  if (any(incomplete)) {
    .scf_stop(
      "Required metadata contains ", sum(incomplete),
      " cell(s) with missing sample, cell type, or treatment values."
    )
  }
  if (any(!nzchar(cell_metadata$sample)) || any(!nzchar(cell_metadata$celltype))) {
    .scf_stop("Sample and cell-type labels must not be empty strings.")
  }

  cell_metadata$treatment <- .map_factorial_treatment(
    cell_metadata$treatment_input,
    treatment_map = treatment_map,
    treatment_patterns = treatment_patterns
  )

  sample_pairs <- unique(cell_metadata[c("sample", "treatment")])
  sample_counts <- table(sample_pairs$sample)
  ambiguous_samples <- names(sample_counts)[sample_counts != 1L]
  if (length(ambiguous_samples) > 0L) {
    .scf_stop(
      "Each sample must map to exactly one treatment. Conflicting sample(s): ",
      paste(ambiguous_samples, collapse = ", "), "."
    )
  }

  sample_metadata <- sample_pairs[match(unique(cell_metadata$sample), sample_pairs$sample), ]
  sample_metadata$ICB <- factor(
    sample_metadata$treatment %in% c("ICB", "Combination"),
    levels = c(FALSE, TRUE)
  )
  sample_metadata$Partner <- factor(
    sample_metadata$treatment %in% c("Partner", "Combination"),
    levels = c(FALSE, TRUE)
  )
  rownames(sample_metadata) <- sample_metadata$sample

  observed_groups <- unique(as.character(sample_metadata$treatment))
  missing_groups <- setdiff(.scf_treatment_levels, observed_groups)
  if (length(missing_groups) > 0L) {
    .scf_stop(
      "The factorial design is incomplete; missing treatment group(s): ",
      paste(missing_groups, collapse = ", "), "."
    )
  }

  cell_metadata$treatment <- factor(
    cell_metadata$treatment,
    levels = .scf_treatment_levels
  )
  sample_metadata$treatment <- factor(
    sample_metadata$treatment,
    levels = .scf_treatment_levels
  )

  message(
    "Prepared factorial metadata for ", nrow(sample_metadata),
    " samples and ", nrow(cell_metadata), " cells."
  )
  list(cell_metadata = cell_metadata, sample_metadata = sample_metadata)
}

.scf_treatment_levels <- c("Control", "ICB", "Partner", "Combination")

.map_factorial_treatment <- function(x, treatment_map, treatment_patterns) {
  mapped <- rep(NA_character_, length(x))
  canonical <- x %in% .scf_treatment_levels
  mapped[canonical] <- x[canonical]

  if (!is.null(treatment_map)) {
    if (!is.character(treatment_map) || is.null(names(treatment_map)) ||
        any(!nzchar(names(treatment_map)))) {
      .scf_stop("`treatment_map` must be a named character vector.")
    }
    invalid_targets <- setdiff(unique(unname(treatment_map)), .scf_treatment_levels)
    if (length(invalid_targets) > 0L) {
      .scf_stop(
        "`treatment_map` contains non-canonical target label(s): ",
        paste(invalid_targets, collapse = ", "), "."
      )
    }
    matched <- match(x, names(treatment_map))
    use_map <- is.na(mapped) & !is.na(matched)
    mapped[use_map] <- unname(treatment_map[matched[use_map]])
  }

  if (!is.null(treatment_patterns)) {
    if (!is.character(treatment_patterns) || is.null(names(treatment_patterns)) ||
        any(!names(treatment_patterns) %in% .scf_treatment_levels)) {
      .scf_stop(
        "`treatment_patterns` must be named with canonical treatment labels."
      )
    }
    for (label in names(treatment_patterns)) {
      matched <- is.na(mapped) & grepl(treatment_patterns[[label]], x)
      mapped[matched] <- label
    }
  }

  unmapped <- unique(x[is.na(mapped)])
  if (length(unmapped) > 0L) {
    .scf_stop(
      "Unable to map treatment value(s): ",
      paste(utils::head(unmapped, 10L), collapse = ", "), "."
    )
  }
  mapped
}

