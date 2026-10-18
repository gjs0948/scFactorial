.scf_abundance_conditions <- c("Control", "ICB", "Partner", "Combination")
.scf_abundance_effect_columns <- c(
  "study_id", "analysis_level", "cell_type", "transformation", "n_samples",
  "n_control", "n_icb", "n_partner", "n_combination",
  "n_nonzero_control", "n_nonzero_icb", "n_nonzero_partner", "n_nonzero_combination",
  "interaction_effect", "SE", "CI95_low", "CI95_high", "P_value", "FDR",
  "raw_interaction_descriptive", "control_proportion", "icb_proportion",
  "partner_proportion", "combination_proportion", "model_status",
  "diagnostic_message", "batch_status", "subject_status", "denominator_scope",
  "influence_flag"
)

.scf_abundance_counts <- function(x, sample_data) {
  if (inherits(x, "DesignSummary")) {
    validate_design_summary(x)
    tab <- table(factor(x$cell_metadata$celltype), factor(x$cell_metadata$sample,
      levels = x$sample_summary$sample))
    counts <- unclass(tab)
    if (is.null(sample_data)) sample_data <- x$sample_summary
  } else {
    if (!is.matrix(x) && !inherits(x, "Matrix")) {
      .scf_stop("`x` must be a DesignSummary or a celltype-by-sample count matrix.")
    }
    counts <- as.matrix(x)
  }
  if (is.null(rownames(counts)) || is.null(colnames(counts)) ||
      anyDuplicated(rownames(counts)) || anyDuplicated(colnames(counts))) {
    .scf_stop("The count matrix needs unique cell-type row names and sample column names.")
  }
  if (!is.numeric(counts) || anyNA(counts) || any(!is.finite(counts)) ||
      any(counts < 0) || any(counts != floor(counts))) {
    .scf_stop("Abundance counts must be finite, non-negative integers.")
  }
  list(counts = counts, sample_data = sample_data)
}

.scf_prepare_abundance_samples <- function(sample_data, counts) {
  .scf_validate_data_frame(sample_data, "sample_data",
    c("sample", "condition", "ConditionA", "ConditionB"))
  if (anyDuplicated(sample_data$sample)) .scf_stop("`sample_data$sample` must be unique.")
  if (!setequal(as.character(sample_data$sample), colnames(counts))) {
    .scf_stop("Count-matrix samples and `sample_data$sample` must match exactly.")
  }
  sample_data <- sample_data[match(colnames(counts), sample_data$sample), , drop = FALSE]
  condition <- as.character(sample_data$condition)
  condition[condition == "ConditionA"] <- "ICB"
  condition[condition == "ConditionB"] <- "Partner"
  sample_data$condition <- condition
  if (anyNA(condition) || !setequal(unique(condition), .scf_abundance_conditions)) {
    .scf_stop("Exactly Control, ICB, Partner, and Combination conditions are required.")
  }
  expected_a <- condition %in% c("ICB", "Combination")
  expected_b <- condition %in% c("Partner", "Combination")
  if (!identical(as.logical(sample_data$ConditionA), expected_a) ||
      !identical(as.logical(sample_data$ConditionB), expected_b)) {
    .scf_stop("ConditionA/ConditionB indicators conflict with `condition`.")
  }
  sample_data$condition <- factor(condition, levels = .scf_abundance_conditions)
  sample_data
}

.scf_speckle_transform <- function(counts, transform) {
  .scf_require_namespace("speckle")
  clusters <- unlist(lapply(seq_len(ncol(counts)), function(j)
    rep(rownames(counts), counts[, j])), use.names = FALSE)
  sample <- rep(colnames(counts), colSums(counts))
  if (!length(clusters)) .scf_stop("No annotated cells are available.")
  result <- speckle::getTransformedProps(
    clusters = factor(clusters, levels = rownames(counts)),
    sample = factor(sample, levels = colnames(counts)), transform = transform)
  if (!identical(dim(result$Counts), dim(counts)) ||
      !identical(rownames(result$Counts), rownames(counts)) ||
      !identical(colnames(result$Counts), colnames(counts)) ||
      !identical(as.numeric(result$Counts), as.numeric(counts))) {
    .scf_stop("speckle transformation changed count-matrix identity or orientation.")
  }
  result
}

.scf_abundance_blockers <- function(sample_data, batch_col, subject_col) {
  blockers <- character()
  subject_status <- "not_provided"
  if (!is.null(subject_col)) {
    if (!subject_col %in% names(sample_data)) .scf_stop("Unknown `subject_col`: ", subject_col, ".")
    subject <- as.character(sample_data[[subject_col]])
    known <- !is.na(subject) & nzchar(subject) & subject != "NA"
    if (anyDuplicated(subject[known])) {
      blockers <- c(blockers, "repeated_subject_requires_correlated_model")
      subject_status <- "repeated_STOP"
    } else if (!all(known)) {
      subject_status <- "partly_unknown"
    } else subject_status <- "independent_unique"
  }
  if ("independence_status" %in% names(sample_data)) {
    status <- tolower(as.character(sample_data$independence_status))
    confirmed <- grepl("confirmed independent|independence confirmed", status)
    if (!all(confirmed)) blockers <- c(blockers, "independence_not_confirmed")
    if (!all(confirmed)) subject_status <- "independence_unconfirmed_STOP"
  } else if (is.null(subject_col)) {
    blockers <- c(blockers, "independence_not_confirmed")
    subject_status <- "independence_unconfirmed_STOP"
  }
  if ("shared_control_status" %in% names(sample_data) &&
      any(!tolower(as.character(sample_data$shared_control_status)) %in% c("none", "confirmed_none"))) {
    blockers <- c(blockers, "shared_control_not_resolved")
  }
  batch_status <- "not_used"
  if (!is.null(batch_col)) {
    if (!batch_col %in% names(sample_data)) .scf_stop("Unknown `batch_col`: ", batch_col, ".")
    batch <- as.character(sample_data[[batch_col]])
    if (anyNA(batch) || any(!nzchar(batch))) {
      blockers <- c(blockers, "batch_missing")
      batch_status <- "missing_STOP"
    } else {
      condition_by_batch <- table(batch, sample_data$condition) > 0
      confounded <- all(rowSums(condition_by_batch) == 1L)
      if (confounded) blockers <- c(blockers, "batch_condition_completely_confounded")
      batch_status <- if (confounded) "confounded_STOP" else "adjusted"
    }
  }
  list(blockers = unique(blockers), batch_status = batch_status,
       subject_status = subject_status)
}

.scf_abundance_design <- function(sample_data, batch_col) {
  condition <- sample_data$condition
  if (is.null(batch_col)) {
    design <- stats::model.matrix(~ 0 + condition)
  } else {
    batch <- factor(sample_data[[batch_col]])
    design <- stats::model.matrix(~ 0 + condition + batch)
  }
  colnames(design) <- sub("^condition", "", colnames(design))
  contrast <- rep(0, ncol(design)); names(contrast) <- colnames(design)
  needed <- .scf_abundance_conditions
  if (!all(needed %in% names(contrast))) return(list(design = design, contrast = contrast, valid = FALSE))
  contrast[c("Control", "ICB", "Partner", "Combination")] <- c(1, -1, -1, 1)
  valid <- qr(design)$rank == ncol(design) && nrow(design) > ncol(design)
  list(design = design, contrast = contrast, valid = valid)
}

.scf_fit_abundance_one <- function(y, raw, counts, sample_data, transform,
                                   design_info, global, min_samples_per_condition,
                                   min_nonzero_samples_per_condition,
                                   min_total_celltype_cells, robust, cell_type,
                                   denominator_scope, do_loo = TRUE) {
  group <- as.character(sample_data$condition)
  n_group <- stats::setNames(vapply(.scf_abundance_conditions, function(g) sum(group == g), integer(1)), .scf_abundance_conditions)
  nz_group <- stats::setNames(vapply(.scf_abundance_conditions, function(g) sum(counts[group == g] > 0), integer(1)), .scf_abundance_conditions)
  means <- stats::setNames(vapply(.scf_abundance_conditions, function(g) mean(raw[group == g]), numeric(1)), .scf_abundance_conditions)
  contribution <- if (sum(counts) > 0) max(counts) / sum(counts) else 1
  blockers <- global$blockers
  blockers <- c(blockers,
    if (any(n_group < min_samples_per_condition)) "samples_per_condition_below_minimum",
    if (any(nz_group < min_nonzero_samples_per_condition)) "nonzero_samples_per_condition_below_minimum",
    if (sum(counts) < min_total_celltype_cells) "study_wide_celltype_cells_below_minimum",
    if (sum(nz_group > 0) <= 1L) "celltype_present_in_only_one_condition",
    if (contribution > 0.80) "single_sample_contribution_above_80_percent",
    if (!isTRUE(design_info$valid)) "rank_deficient_or_no_residual_df",
    if (!is.finite(stats::var(y)) || stats::var(y) == 0) "zero_transformed_variance")
  blockers <- unique(blockers)
  estimate <- se <- p <- lo <- hi <- NA_real_
  influence <- if (contribution >= 0.5 && contribution <= 0.8) "single_sample_50_to_80_percent" else "none"
  model_status <- if (length(blockers)) "STOP" else if (influence != "none") "PASS_WITH_WARNING" else "PASS"
  if (!length(blockers)) {
    fit <- limma::lmFit(matrix(y, nrow = 1L, dimnames = list(cell_type, NULL)), design_info$design)
    fit <- limma::contrasts.fit(fit, matrix(design_info$contrast, ncol = 1L,
      dimnames = list(names(design_info$contrast), "interaction")))
    fit <- limma::eBayes(fit, robust = robust)
    estimate <- unname(fit$coefficients[1L, 1L]); se <- unname(fit$stdev.unscaled[1L, 1L] * sqrt(fit$s2.post[1L]))
    p <- unname(fit$p.value[1L, 1L]); lo <- estimate - stats::qt(0.975, fit$df.total[1L]) * se
    hi <- estimate + stats::qt(0.975, fit$df.total[1L]) * se
    if (do_loo) {
      loo <- vapply(seq_along(y), function(drop) {
        keep <- seq_along(y) != drop
        d <- design_info$design[keep, , drop = FALSE]
        if (qr(d)$rank < ncol(d) || nrow(d) <= ncol(d)) return(NA_real_)
        f <- limma::lmFit(matrix(y[keep], nrow = 1L), d)
        f <- limma::contrasts.fit(f, matrix(design_info$contrast, ncol = 1L))
        unname(f$coefficients[1L, 1L])
      }, numeric(1))
      direction_flip <- any(sign(loo[is.finite(loo)]) != sign(estimate))
      large_change <- any(abs(loo - estimate) > se, na.rm = TRUE)
      if (direction_flip || large_change) {
        influence <- paste(c(if (direction_flip) "loo_direction_flip", if (large_change) "loo_change_gt_1SE"), collapse = ";")
        model_status <- "PASS_WITH_WARNING"
      }
    }
  }
  data.frame(study_id = if ("study_id" %in% names(sample_data)) as.character(sample_data$study_id[1L]) else NA_character_,
    analysis_level = if ("analysis_level" %in% names(sample_data)) as.character(sample_data$analysis_level[1L]) else NA_character_,
    cell_type = cell_type, transformation = transform, n_samples = length(y),
    n_control = n_group["Control"], n_icb = n_group["ICB"], n_partner = n_group["Partner"], n_combination = n_group["Combination"],
    n_nonzero_control = nz_group["Control"], n_nonzero_icb = nz_group["ICB"], n_nonzero_partner = nz_group["Partner"], n_nonzero_combination = nz_group["Combination"],
    interaction_effect = estimate, SE = se, CI95_low = lo, CI95_high = hi, P_value = p, FDR = NA_real_,
    raw_interaction_descriptive = means["Combination"] - means["ICB"] - means["Partner"] + means["Control"],
    control_proportion = means["Control"], icb_proportion = means["ICB"], partner_proportion = means["Partner"], combination_proportion = means["Combination"],
    model_status = model_status, diagnostic_message = if (length(blockers)) paste(blockers, collapse = ";") else if (influence != "none") influence else NA_character_,
    batch_status = global$batch_status, subject_status = global$subject_status,
    denominator_scope = denominator_scope, influence_flag = influence,
    stringsAsFactors = FALSE, check.names = FALSE)
}

#' Fit a transformed-proportion 2 x 2 abundance interaction
#'
#' Uses `speckle::getTransformedProps()` for the propeller transformation and
#' limma for the auditable Combination - ICB - Partner + Control contrast.
#'
#' @param x A `DesignSummary` or non-negative integer celltype-by-sample matrix.
#' @param sample_data Sample-level metadata for matrix input.
#' @param transform Primary transformation, `"asin"` or `"logit"`.
#' @param batch_col Optional sample-level batch column.
#' @param subject_col Optional sample-level biological-subject column.
#' @param min_total_cells_per_sample Primary denominator QC threshold.
#' @param min_samples_per_condition Minimum samples in each condition.
#' @param min_nonzero_samples_per_condition Minimum nonzero samples for each cell type and condition.
#' @param min_total_celltype_cells Minimum study-wide cells for a cell type.
#' @param robust Use robust limma empirical Bayes moderation.
#' @param p_adjust_method Multiple-testing method within this study/level/transformation.
#' @param verbose Emit transformation messages.
#' @return An `AbundanceInteractionResult`.
#' @export
fit_abundance_interaction <- function(
    x, sample_data = NULL, transform = c("asin", "logit"), batch_col = NULL,
    subject_col = NULL, min_total_cells_per_sample = 200L,
    min_samples_per_condition = 3L, min_nonzero_samples_per_condition = 2L,
    min_total_celltype_cells = 50L, robust = TRUE,
    p_adjust_method = "BH", verbose = TRUE) {
  transform <- match.arg(transform)
  parsed <- .scf_abundance_counts(x, sample_data)
  counts <- parsed$counts
  sample_data <- .scf_prepare_abundance_samples(parsed$sample_data, counts)
  totals <- colSums(counts)
  keep <- totals >= min_total_cells_per_sample
  sample_qc <- data.frame(sample = colnames(counts), total_cells = totals,
    pass_200 = totals >= min_total_cells_per_sample, pass_500 = totals >= 500L,
    pass_1000 = totals >= 1000L,
    sample_qc_status = ifelse(keep, "PASS", "FAIL"), stringsAsFactors = FALSE)
  counts <- counts[, keep, drop = FALSE]
  sample_data <- sample_data[keep, , drop = FALSE]
  if (!ncol(counts)) .scf_stop("No sample passes total annotated-cell QC.")
  global <- .scf_abundance_blockers(sample_data, batch_col, subject_col)
  design_info <- .scf_abundance_design(sample_data, batch_col)
  transformations <- unique(c(transform, setdiff(c("asin", "logit"), transform)))
  propeller <- lapply(transformations, function(z) {
    if (!verbose) suppressMessages(.scf_speckle_transform(counts, z)) else .scf_speckle_transform(counts, z)
  })
  names(propeller) <- transformations
  denominator_scope <- if ("denominator_scope" %in% names(sample_data)) as.character(sample_data$denominator_scope[1L]) else NA_character_
  fit_one_transform <- function(z) {
    p <- propeller[[z]]
    rows <- lapply(rownames(counts), function(ct) .scf_fit_abundance_one(
      p$TransformedProps[ct, ], p$Proportions[ct, ], counts[ct, ], sample_data,
      z, design_info, global, min_samples_per_condition,
      min_nonzero_samples_per_condition, min_total_celltype_cells,
      robust, ct, denominator_scope))
    out <- do.call(rbind, rows)
    eligible <- out$model_status != "STOP" & is.finite(out$P_value)
    if (any(eligible)) {
      joint <- limma::lmFit(as.matrix(p$TransformedProps[out$cell_type[eligible], , drop = FALSE]),
                            design_info$design)
      joint <- limma::contrasts.fit(joint, matrix(design_info$contrast, ncol = 1L,
        dimnames = list(names(design_info$contrast), "interaction")))
      joint <- limma::eBayes(joint, robust = robust)
      estimate <- as.numeric(joint$coefficients[, 1L])
      se <- as.numeric(joint$stdev.unscaled[, 1L] * sqrt(joint$s2.post))
      critical <- stats::qt(0.975, joint$df.total)
      out$interaction_effect[eligible] <- estimate
      out$SE[eligible] <- se
      out$CI95_low[eligible] <- estimate - critical * se
      out$CI95_high[eligible] <- estimate + critical * se
      out$P_value[eligible] <- as.numeric(joint$p.value[, 1L])
    }
    out$FDR[eligible] <- stats::p.adjust(out$P_value[eligible], method = p_adjust_method)
    rownames(out) <- NULL
    out
  }
  all_effects <- lapply(transformations, fit_one_transform)
  names(all_effects) <- transformations
  primary <- all_effects[[transform]]
  other <- all_effects[[setdiff(transformations, transform)[1L]]]
  matched <- match(primary$cell_type, other$cell_type)
  discordant <- primary$model_status != "STOP" & other$model_status[matched] != "STOP" &
    sign(primary$interaction_effect) != sign(other$interaction_effect[matched])
  primary$model_status[discordant] <- "PASS_WITH_WARNING"
  primary$influence_flag[discordant] <- paste0(primary$influence_flag[discordant],
    ifelse(primary$influence_flag[discordant] == "none", "", ";"), "asin_logit_direction_discordant")
  primary$diagnostic_message[discordant] <- primary$influence_flag[discordant]
  sample_tables <- lapply(rownames(counts), function(ct) data.frame(
    study_id = if ("study_id" %in% names(sample_data)) sample_data$study_id else NA_character_,
    analysis_level = if ("analysis_level" %in% names(sample_data)) sample_data$analysis_level else NA_character_,
    sample = as.character(sample_data$sample), condition = as.character(sample_data$condition),
    ICB = as.integer(sample_data$ConditionA), Partner = as.integer(sample_data$ConditionB),
    batch = if (is.null(batch_col)) NA_character_ else as.character(sample_data[[batch_col]]),
    subject_id = if (is.null(subject_col)) NA_character_ else as.character(sample_data[[subject_col]]),
    cell_type = ct, cell_count = counts[ct, ], total_cells = colSums(counts),
    raw_proportion = propeller$asin$Proportions[ct, ],
    asin_proportion = propeller$asin$TransformedProps[ct, ],
    logit_proportion = propeller$logit$TransformedProps[ct, ],
    denominator_scope = denominator_scope, sample_qc_status = "PASS",
    stringsAsFactors = FALSE))
  sample_proportions <- do.call(rbind, sample_tables); rownames(sample_proportions) <- NULL
  celltype_qc <- primary[c("cell_type", "n_control", "n_icb", "n_partner", "n_combination",
    "n_nonzero_control", "n_nonzero_icb", "n_nonzero_partner", "n_nonzero_combination",
    "model_status", "diagnostic_message", "influence_flag")]
  for (threshold in c(20L, 50L, 100L)) {
    for (condition_name in .scf_abundance_conditions) {
      column <- paste0("n_", tolower(condition_name), "_samples_ge", threshold)
      idx <- as.character(sample_data$condition) == condition_name
      celltype_qc[[column]] <- rowSums(counts[, idx, drop = FALSE] >= threshold)
    }
  }
  .new_abundance_interaction_result(sample_proportions, primary, other,
    design_info$design, celltype_qc, sample_qc,
    parameters = list(transform = transform, batch_col = batch_col, subject_col = subject_col,
      min_total_cells_per_sample = min_total_cells_per_sample,
      min_samples_per_condition = min_samples_per_condition,
      min_nonzero_samples_per_condition = min_nonzero_samples_per_condition,
      min_total_celltype_cells = min_total_celltype_cells, robust = robust,
      p_adjust_method = p_adjust_method, speckle_version = as.character(utils::packageVersion("speckle"))),
    provenance = .scf_new_provenance(match.call()))
}

#' Extract abundance interaction effects
#' @param x An `AbundanceInteractionResult`.
#' @param sensitivity Return alternate-transformation sensitivity results.
#' @return A standardized effects data frame.
#' @export
get_abundance_effects <- function(x, sensitivity = FALSE) {
  validate_abundance_interaction_result(x)
  if (isTRUE(sensitivity)) x$sensitivity else x$effects
}
