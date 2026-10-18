#' Run cross-study interaction meta-analysis
#'
#' @param interactions A named list of InteractionResult objects. Names are
#'   unique study identifiers.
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
      is.na(min_studies) || min_studies < 3L || min_studies %% 1 != 0) {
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
      table <- interaction$celltype_results[[celltype]]$effects$interaction
      data.frame(
        gene = table$gene,
        study = study,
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
    leave_one_out <- list()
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
      leave_one_out[[gene]] <- fit$leave_one_out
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
      leave_one_out = leave_one_out,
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
  list(
    summary = summary,
    model = fit,
    leave_one_out = metafor::leave1out(fit)
  )
}

.scf_direction_consistency <- function(effect) {
  signs <- sign(effect)
  signs <- signs[signs != 0]
  if (length(signs) == 0L) return(NA_real_)
  max(mean(signs > 0), mean(signs < 0))
}
