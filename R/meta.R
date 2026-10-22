#' Run cross-study interaction meta-analysis
#'
#' @param interactions A named list of InteractionResult objects. Names are
#'   unique study identifiers.
#'   Only unshrunk DESeq2 interaction effects with matching native Wald SE
#'   are accepted. Non-PASS model rows are excluded when status is recorded.
#'   Supply one comparable tissue, annotation level and threshold per call.
#' @param method Random-effects estimator. Version 0.1 supports `REML`.
#' @param min_studies Minimum studies required for each cell type and gene.
#' @param celltypes Optional cell types to analyze.
#' @param p_adjust_method Multiple-testing method applied within each cell type.
#' @param verbose Emit progress messages.
#'
#' @return A MetaResult object.
#' @export
meta_interaction <- function(
    interactions,
    method = "REML",
    min_studies = 3L,
    celltypes = NULL,
    p_adjust_method = "BH",
    verbose = TRUE) {
  .scf_assert_named_list(interactions, "interactions")
  if (length(interactions) < 3L || anyDuplicated(names(interactions))) {
    .scf_stop("`interactions` must contain at least three uniquely named studies.")
  }
  for (study in names(interactions)) {
    if (!inherits(interactions[[study]], "InteractionResult")) {
      .scf_stop("Study `", study, "` is not an InteractionResult object.")
    }
    validate_interaction_result(interactions[[study]])
    if (!identical(interactions[[study]]$method, "DESeq2")) {
      .scf_stop(
        "Gene meta-analysis requires DESeq2 interaction results with native " ,
        "Wald lfcSE; study `", study, "` uses `", interactions[[study]]$method,
        "`. Run DESeq2 for the meta-analysis input."
      )
    }
  }
  if (!identical(method, "REML")) {
    .scf_stop("Version 0.1 supports only `method = \"REML\"`.")
  }
  if (!p_adjust_method %in% stats::p.adjust.methods) {
    .scf_stop("Unknown `p_adjust_method`: ", p_adjust_method, ".")
  }
  .scf_assert_scalar(verbose, "verbose", "logical")
  if (!is.numeric(min_studies) || length(min_studies) != 1L ||
      !is.finite(min_studies) || min_studies < 3L || min_studies %% 1 != 0) {
    .scf_stop("`min_studies` must be one integer greater than or equal to 3.")
  }
  .scf_require_namespace("metafor")

  presence <- lapply(interactions, function(x) x$successful_celltypes)
  all_celltypes <- sort(unique(unlist(presence, use.names = FALSE)))
  if (!is.null(celltypes)) {
    unknown <- setdiff(celltypes, all_celltypes)
    if (length(unknown) > 0L) {
      .scf_stop("Unknown cell type(s): ", paste(unknown, collapse = ", "), ".")
    }
    all_celltypes <- unique(as.character(celltypes))
  }
  n_studies <- vapply(
    all_celltypes,
    function(celltype) sum(vapply(presence, function(x) celltype %in% x, logical(1))),
    integer(1)
  )
  availability <- data.frame(
    celltype = all_celltypes,
    n_studies = unname(n_studies),
    eligible = unname(n_studies) >= min_studies,
    stringsAsFactors = FALSE
  )
  eligible <- availability$celltype[availability$eligible]
  results <- list()
  failures <- list()
  messages <- list()
  for (celltype in eligible) {
    if (verbose) message("Running REML meta-analysis: ", celltype)
    study_tables <- lapply(names(interactions), function(study) {
      interaction <- interactions[[study]]
      if (!celltype %in% interaction$successful_celltypes) return(NULL)
      table <- .scf_gene_meta_table(interaction$celltype_results[[celltype]], study, celltype)
      if ("model_status" %in% names(table)) table <- table[!is.na(table$model_status) & table$model_status == "PASS", , drop = FALSE]
      data.frame(
        gene = table$gene,
        study = rep(study, nrow(table)),
        effect = table$log2_fold_change,
        standard_error = table$standard_error,
        stringsAsFactors = FALSE
      )
    })
    study_data <- dplyr::bind_rows(study_tables)
    study_data <- study_data[
      is.finite(study_data$effect) & is.finite(study_data$standard_error) &
        study_data$standard_error > 0,
      ,
      drop = FALSE
    ]
    gene_tables <- split(study_data, study_data$gene)
    summaries <- list()
    models <- list()
    for (gene in names(gene_tables)) {
      gene_data <- gene_tables[[gene]]
      if (length(unique(gene_data$study)) < min_studies) next
      fit <- tryCatch(
        .scf_fit_meta_gene(gene_data, method),
        error = function(error) error
      )
      if (inherits(fit, "error")) {
        messages[[paste(celltype, gene, sep = "::")]] <- data.frame(
          level = "WARNING",
          stage = "meta",
          item = paste(celltype, gene, sep = "/"),
          message = conditionMessage(fit),
          stringsAsFactors = FALSE
        )
        next
      }
      summaries[[gene]] <- fit$summary
      models[[gene]] <- fit$model
    }
    summary <- dplyr::bind_rows(summaries)
    if (nrow(summary) == 0L) {
      failures[[celltype]] <- data.frame(
        celltype = celltype,
        stage = "meta",
        error = "No genes met the study-count and model-fitting requirements.",
        stringsAsFactors = FALSE
      )
      next
    }
    summary$fdr <- stats::p.adjust(summary$p_value, method = p_adjust_method)
    summary <- summary[order(summary$fdr, summary$p_value, na.last = TRUE), .scf_meta_columns]
    results[[celltype]] <- list(
      summary = summary,
      models = models,
      # Leave-one-study-out refits are intentionally not run in this release.
      # Keep the field for object compatibility with earlier schemas.
      leave_one_out = list(),
      study_data = study_data
    )
  }
  .new_meta_result(
    method = method,
    study_ids = names(interactions),
    celltype_availability = availability,
    celltype_results = results,
    failures = if (length(failures) > 0L) .scf_bind_rows(failures) else .scf_empty_failures(),
    parameters = list(
      method = method,
      min_studies = as.integer(min_studies),
      celltypes = celltypes,
      p_adjust_method = p_adjust_method
    ),
    provenance = .scf_new_provenance(match.call()),
    messages = if (length(messages) > 0L) .scf_bind_rows(messages) else NULL
  )
}

.scf_gene_meta_table <- function(result, study, celltype) {
  table <- result$effects$interaction
  context <- paste0("study `", study, "`, cell type `", celltype, "`")
  if (anyNA(table$gene) || anyDuplicated(table$gene)) .scf_stop("Gene IDs must be unique and nonmissing in ", context, ".")
  tagged <- all(c("precision_source", "effect_source", "statistic_type") %in% names(table)) &&
    all(!is.na(table$precision_source) & table$precision_source == "DESeq2_Wald_lfcSE") &&
    all(!is.na(table$effect_source) & table$effect_source == "DESeq2_results_unshrunk") &&
    all(!is.na(table$statistic_type) & table$statistic_type == "wald_z")
  # Older objects can be verified against their stored native DESeq2 model.
  # A method name alone is not evidence of an unshrunk effect/SE pair.
  if (!tagged) {
    coefficient <- result$coefficient_names[["interaction"]]
    if (!inherits(result$model, "DESeqDataSet") || is.null(coefficient))
      .scf_stop("Cannot verify unshrunk DESeq2 Wald precision in ", context, ". Refit with fit_interaction().")
    native <- as.data.frame(DESeq2::results(result$model, name = coefficient))
    i <- match(table$gene, rownames(native))
    if (anyNA(i) || !isTRUE(all.equal(table$log2_fold_change, native$log2FoldChange[i], tolerance = 1e-7)) ||
        !isTRUE(all.equal(table$standard_error, native$lfcSE[i], tolerance = 1e-7)) ||
        !isTRUE(all.equal(table$statistic, native$stat[i], tolerance = 1e-7)))
      .scf_stop("Effect or SE differs from the native unshrunk DESeq2 Wald result in ", context, ".")
  }
  ok <- is.finite(table$log2_fold_change) & is.finite(table$standard_error) & table$standard_error > 0
  if (any(!is.finite(table$statistic[ok])) ||
      !isTRUE(all.equal(table$statistic[ok], table$log2_fold_change[ok] / table$standard_error[ok], tolerance = 1e-7)))
    .scf_stop("Effect, Wald statistic and SE do not match in ", context, "; do not mix shrunk effects and unshrunk precision.")
  table
}

.scf_fit_meta_gene <- function(data, method) {
  fit <- metafor::rma(
    yi = data$effect,
    sei = data$standard_error,
    slab = data$study,
    method = method
  )
  summary <- data.frame(
    gene = data$gene[[1L]],
    consensus_effect = as.numeric(fit$b),
    standard_error = as.numeric(fit$se),
    ci_lower = as.numeric(fit$ci.lb),
    ci_upper = as.numeric(fit$ci.ub),
    statistic = as.numeric(fit$zval),
    p_value = as.numeric(fit$pval),
    fdr = NA_real_,
    tau2 = as.numeric(fit$tau2),
    i2 = as.numeric(fit$I2),
    h2 = as.numeric(fit$H2),
    qe = as.numeric(fit$QE),
    qe_p_value = as.numeric(fit$QEp),
    n_studies = as.integer(fit$k),
    direction_consistency = .scf_direction_consistency(data$effect),
    stringsAsFactors = FALSE
  )
  list(summary = summary, model = fit)
}

.scf_direction_consistency <- function(effect) {
  signs <- sign(effect)
  signs <- signs[signs != 0]
  if (length(signs) == 0L) return(NA_real_)
  max(mean(signs > 0), mean(signs < 0))
}
