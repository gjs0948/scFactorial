#' Score gene programs in factorial pseudobulk samples
#'
#' Program scores are continuous outcomes. Count input is filtered and
#' TMM-normalized to log-CPM before GSVA; log-CPM input is used unchanged.
#'
#' @param x A `PseudoBulk` object or a uniquely named list of matrices.
#' @param gene_sets A uniquely named list of character gene vectors.
#' @param sample_data Sample metadata, either one data frame or a named list.
#' @param input_type `counts` or `logCPM`.
#' @param program_celltypes Optional named list/vector mapping programs to cell types.
#' @param method One scoring method per call: `GSVA` or `ssGSEA`.
#' @param prior_count Prior count for edgeR log-CPM.
#' @param min_genes Minimum matched genes.
#' @param min_coverage Minimum fraction of a program that must be matched.
#' @param kcdf Kernel used by GSVA.
#' @param keep_expression Store normalized expression matrices.
#' @param BPPARAM A BiocParallel parameter; defaults to `SerialParam()`.
#' @param verbose Emit progress messages.
#' @return A `ProgramScore` object containing raw and within-cell-type Z scores.
#' @importFrom statmod gauss.quad
#' @export
score_programs <- function(x, gene_sets, sample_data = NULL,
                           input_type = c("counts", "logCPM"),
                           program_celltypes = NULL, method = c("GSVA", "ssGSEA"),
                           prior_count = 1, min_genes = 5L, min_coverage = 0.5,
                           kcdf = "Gaussian", keep_expression = TRUE,
                           BPPARAM = NULL, verbose = TRUE) {
  input_type <- match.arg(input_type); method <- match.arg(method)
  if (!is.list(gene_sets) || !length(gene_sets) || is.null(names(gene_sets)) ||
      any(!nzchar(names(gene_sets))) || anyDuplicated(names(gene_sets)))
    .scf_stop("`gene_sets` must be a non-empty, uniquely named list.")
  gene_sets <- lapply(gene_sets, function(z) unique(as.character(z[!is.na(z) & nzchar(z)])))
  if (inherits(x, "PseudoBulk")) {
    validate_pseudobulk(x); matrices <- x$counts
    metadata <- x$celltype_sample_data
  } else {
    matrices <- x; metadata <- sample_data
    if (!is.list(matrices) || is.null(names(matrices)) || any(!nzchar(names(matrices))))
      .scf_stop("`x` must be a PseudoBulk object or named matrix list.")
    if (is.data.frame(metadata)) metadata <- stats::setNames(rep(list(metadata), length(matrices)), names(matrices))
    if (!is.list(metadata) || !all(names(matrices) %in% names(metadata)))
      .scf_stop("External matrices require global or cell-type-named `sample_data`.")
  }
  if (is.null(BPPARAM)) BPPARAM <- BiocParallel::SerialParam(progressbar = FALSE)
  expression <- raw <- z <- metadata_out <- qc <- list(); coverage <- failures <- list()
  for (celltype in names(matrices)) {
    mat <- matrices[[celltype]]; md <- as.data.frame(metadata[[celltype]], stringsAsFactors = FALSE)
    fit <- tryCatch({
      .scf_assert_columns(md, c("sample", "condition", "ConditionA", "ConditionB"), "sample_data")
      if (is.null(rownames(mat)) || is.null(colnames(mat)) || anyDuplicated(rownames(mat)))
        .scf_stop("Expression matrices require unique gene row names and sample column names.")
      if (!setequal(colnames(mat), md$sample)) .scf_stop("Matrix and sample metadata contain different samples.")
      md <- md[match(colnames(mat), md$sample), , drop = FALSE]
      if (input_type == "counts") {
        design <- stats::model.matrix(~ 0 + factor(condition, levels = .scf_condition_levels), md)
        y <- edgeR::DGEList(counts = round(mat)); keep <- edgeR::filterByExpr(y, design = design)
        if (!any(keep)) .scf_stop("No genes remain after `filterByExpr`.")
        y <- edgeR::calcNormFactors(y[keep, , keep.lib.sizes = FALSE], method = "TMM")
        expr <- edgeR::cpm(y, log = TRUE, prior.count = prior_count)
        sample_qc <- data.frame(celltype, sample = colnames(expr), library_size = y$samples$lib.size,
          norm_factor = y$samples$norm.factors, input_type, stringsAsFactors = FALSE)
      } else {
        expr <- as.matrix(mat)
        sample_qc <- data.frame(celltype, sample = colnames(expr), library_size = NA_real_,
          norm_factor = 1, input_type, stringsAsFactors = FALSE)
      }
      applicable <- names(gene_sets)
      if (!is.null(program_celltypes)) {
        mapping <- program_celltypes
        applicable <- names(gene_sets)[vapply(names(gene_sets), function(id) {
          target <- mapping[[id]]; !is.null(target) && celltype %in% target
        }, logical(1))]
      }
      sets <- gene_sets[applicable]; used <- lapply(sets, intersect, y = rownames(expr))
      cov <- data.frame(celltype, program_id = applicable, original_size = lengths(sets),
        matched_size = lengths(used), coverage = lengths(used) / pmax(lengths(sets), 1L), stringsAsFactors = FALSE)
      cov$status <- ifelse(cov$matched_size < min_genes, "TOO_FEW_GENES",
        ifelse(cov$coverage < min_coverage, "LOW_COVERAGE", "PASS"))
      usable <- used[cov$status == "PASS"]
      score <- matrix(numeric(), 0L, ncol(expr), dimnames = list(NULL, colnames(expr)))
      if (length(usable)) {
        param <- if (method == "GSVA") GSVA::gsvaParam(expr, usable, minSize = min_genes,
          maxSize = Inf, kcdf = kcdf, sparse = FALSE, verbose = verbose) else
          GSVA::ssgseaParam(expr, usable, minSize = min_genes, maxSize = Inf,
            normalize = TRUE, verbose = verbose)
        score <- as.matrix(GSVA::gsva(param, BPPARAM = BPPARAM, verbose = verbose))
      }
      zs <- t(scale(t(score))); row_sd <- apply(score, 1L, stats::sd)
      zero <- !is.finite(row_sd) | row_sd == 0
      if (any(zero)) cov$status[match(rownames(score)[zero], cov$program_id)] <- "ZERO_VARIANCE"
      zs[!is.finite(zs)] <- NA_real_
      list(expr = expr, raw = score, z = zs, md = md, qc = sample_qc, coverage = cov)
    }, error = function(e) e)
    if (inherits(fit, "error")) failures[[celltype]] <- data.frame(celltype, stage = "score", error = conditionMessage(fit)) else {
      expression[[celltype]] <- fit$expr; raw[[celltype]] <- fit$raw; z[[celltype]] <- fit$z
      metadata_out[[celltype]] <- fit$md; qc[[celltype]] <- fit$qc; coverage[[celltype]] <- fit$coverage
    }
  }
  result <- .new_program_score(if (keep_expression) expression else list(), raw, z,
    dplyr::bind_rows(coverage), dplyr::bind_rows(qc), metadata_out, method,
    dplyr::bind_rows(failures), list(input_type = input_type, prior_count = prior_count,
      min_genes = as.integer(min_genes), min_coverage = min_coverage, kcdf = kcdf,
      keep_expression = keep_expression), .scf_new_provenance(match.call()))
  if (inherits(x, "PseudoBulk") && !is.null(x$design_audit)) result$design_audit <- x$design_audit
  result
}

#' Fit factorial interactions to program scores
#' @param scores A `ProgramScore` object.
#' @param inference_scale Use within-study Z scores or raw scores.
#' @param robust Use robust empirical Bayes moderation.
#' @param min_programs_ebayes Minimum estimable programs for empirical Bayes.
#' @param p_adjust_method FDR method, applied within each cell type.
#' @param verbose Emit progress messages.
#' @return A `ProgramInteractionResult`.
#' @export
fit_program_interaction <- function(scores, inference_scale = c("z", "raw"), robust = TRUE,
                                    min_programs_ebayes = 3L, p_adjust_method = "BH", verbose = TRUE) {
  validate_program_score(scores); inference_scale <- match.arg(inference_scale)
  source <- if (inference_scale == "z") scores$z_scores else scores$raw_scores
  results <- rows <- failures <- list()
  contrast <- c(Control = 1, ConditionA = -1, ConditionB = -1, Combination = 1)
  for (celltype in names(source)) {
    ans <- tryCatch({
      y <- source[[celltype]]; md <- scores$sample_data[[celltype]][match(colnames(y), scores$sample_data[[celltype]]$sample), , drop = FALSE]
      valid <- rowSums(is.finite(y)) == ncol(y) & apply(y, 1L, stats::sd) > 0
      y <- y[valid, , drop = FALSE]; if (!nrow(y)) .scf_stop("No non-zero-variance programs are estimable.")
      design <- stats::model.matrix(~ 0 + factor(condition, levels = .scf_condition_levels), md)
      colnames(design) <- .scf_condition_levels
      if (qr(design)$rank < 4L) .scf_stop("Four-group program design is not full rank.")
      fit <- limma::lmFit(y, design); fit <- limma::contrasts.fit(fit, matrix(contrast, ncol = 1L))
      engine <- if (nrow(y) >= min_programs_ebayes) "limma_ebayes" else "lm"
      if (engine == "limma_ebayes") {
        fit <- limma::eBayes(fit, robust = robust); tab <- limma::topTable(fit, coef = 1, number = Inf, sort.by = "none")
        out <- data.frame(program_id = rownames(tab), effect = tab$logFC, standard_error = fit$stdev.unscaled[, 1] * sqrt(fit$s2.post), statistic = tab$t, p_value = tab$P.Value)
      } else {
        se <- fit$stdev.unscaled[, 1] * fit$sigma; stat <- fit$coefficients[, 1] / se
        out <- data.frame(program_id = rownames(y), effect = fit$coefficients[, 1], standard_error = se,
          statistic = stat, p_value = 2 * stats::pt(-abs(stat), df = fit$df.residual))
      }
      out$celltype <- celltype; out$scoring_method <- scores$scoring_method; out$inference_scale <- inference_scale
      out$fdr <- stats::p.adjust(out$p_value, p_adjust_method); out$engine <- engine
      if (!is.null(scores$design_audit)) {
        out$model_status <- scores$design_audit$audit_status[match(celltype, scores$design_audit$celltype)]
      }
      list(model = fit, effects = out)
    }, error = function(e) e)
    if (inherits(ans, "error")) failures[[celltype]] <- data.frame(celltype, stage = "program_interaction", error = conditionMessage(ans)) else {
      results[[celltype]] <- ans; rows[[celltype]] <- ans$effects
    }
  }
  effects <- dplyr::bind_rows(rows)
  if (!ncol(effects)) effects <- data.frame(celltype = character(), program_id = character(), effect = numeric(),
    standard_error = numeric(), p_value = numeric(), fdr = numeric())
  .new_program_interaction(scores$scoring_method, inference_scale, results, effects,
    dplyr::bind_rows(failures), scores$provenance,
    list(robust = robust, min_programs_ebayes = as.integer(min_programs_ebayes), p_adjust_method = p_adjust_method),
    .scf_new_provenance(match.call()))
}

#' Meta-analyze program interactions across studies
#' @param results Named list of `ProgramInteractionResult` objects.
#'   Use comparable tissues, annotations, thresholds and scoring protocols.
#'   Scoring methods and raw/z inference scales are pooled separately.
#' @param method Random-effects estimator passed to `metafor`.
#' @param test Test passed to `metafor`; defaults to Knapp-Hartung.
#' @param min_studies Minimum studies per exact cell-type/program/method stratum.
#' @param celltypes Optional cell types to retain.
#' @param p_adjust_method FDR method within cell type.
#' @param verbose Emit progress messages.
#' @return A `ProgramMetaResult`.
#' @export
meta_program_interaction <- function(results, method = "REML", test = "knha", min_studies = 3L,
                                     celltypes = NULL, p_adjust_method = "BH", verbose = TRUE) {
  .scf_assert_scalar(min_studies, "min_studies", "numeric")
  if (!is.finite(min_studies) || min_studies < 3L || min_studies %% 1 != 0) .scf_stop("`min_studies` must be an integer greater than or equal to 3.")
  .scf_assert_named_list(results, "results")
  if (length(results) < min_studies || anyDuplicated(names(results)))
    .scf_stop("`results` must contain at least `min_studies` uniquely named studies.")
  if (!p_adjust_method %in% stats::p.adjust.methods) .scf_stop("Unknown `p_adjust_method`.")
  tables <- Map(function(x, id) {
    validate_program_interaction_result(x)
    z <- x$effects
    z$study <- rep(id, nrow(z))
    if (!nrow(z)) {
      z$scoring_method <- character()
      z$inference_scale <- character()
    }
    z
  }, results, names(results))
  dat <- dplyr::bind_rows(tables); if (!is.null(celltypes)) dat <- dat[dat$celltype %in% celltypes, , drop = FALSE]
  .scf_assert_columns(dat, c("scoring_method", "inference_scale"), "program effects")
  if (anyNA(dat$inference_scale) || any(!dat$inference_scale %in% c("raw", "z"))) .scf_stop("Unknown program inference scale.")
  identity_cols <- c("study", "celltype", "program_id", "scoring_method", "inference_scale")
  if (anyDuplicated(dat[identity_cols])) .scf_stop("Duplicate study/program effects cannot be counted as independent studies.")
  if ("model_status" %in% names(dat)) dat <- dat[!is.na(dat$model_status) & dat$model_status == "PASS", , drop = FALSE]
  key <- interaction(dat$celltype, dat$program_id, dat$scoring_method, dat$inference_scale, drop = TRUE, lex.order = TRUE)
  models <- rows <- failures <- list()
  for (k in levels(key)) {
    d <- dat[key == k & is.finite(dat$effect) & is.finite(dat$standard_error) & dat$standard_error > 0, , drop = FALSE]
    if (nrow(d) < min_studies) next
    id <- paste(d$celltype[1], d$program_id[1], d$scoring_method[1], d$inference_scale[1], sep = "::")
    fit <- tryCatch(metafor::rma.uni(yi = d$effect, sei = d$standard_error, method = method, test = test), error = function(e) e)
    if (inherits(fit, "error")) { failures[[id]] <- data.frame(item = id, stage = "program_meta", error = conditionMessage(fit)); next }
    pred <- stats::predict(fit); models[[id]] <- fit
    rows[[id]] <- data.frame(celltype = d$celltype[1], program_id = d$program_id[1], scoring_method = d$scoring_method[1],
      inference_scale = d$inference_scale[1],
      effect = as.numeric(fit$b), standard_error = fit$se, ci_lower = fit$ci.lb, ci_upper = fit$ci.ub,
      prediction_lower = pred$pi.lb, prediction_upper = pred$pi.ub, tau2 = fit$tau2, i2 = fit$I2,
      q = fit$QE, q_p_value = fit$QEp, direction_consistency = max(mean(d$effect >= 0), mean(d$effect <= 0)),
      n_studies = nrow(d), p_value = fit$pval, stringsAsFactors = FALSE)
  }
  out <- dplyr::bind_rows(rows)
  if (nrow(out)) out$fdr <- stats::ave(out$p_value, interaction(out$celltype, out$scoring_method, out$inference_scale, drop = TRUE), FUN = function(p) stats::p.adjust(p, p_adjust_method)) else
    out <- data.frame(celltype = character(), program_id = character(), scoring_method = character(), inference_scale = character(), effect = numeric(),
      standard_error = numeric(), ci_lower = numeric(), ci_upper = numeric(), prediction_lower = numeric(),
      prediction_upper = numeric(), tau2 = numeric(), i2 = numeric(), q = numeric(), q_p_value = numeric(),
      direction_consistency = numeric(), n_studies = integer(), p_value = numeric(), fdr = numeric())
  # Leave-one-study-out refits are intentionally not run in this release.
  # Keep an empty compatibility field in the result schema.
  .new_program_meta(method, test, out, models, list(), dplyr::bind_rows(failures),
    list(min_studies = as.integer(min_studies), p_adjust_method = p_adjust_method), .scf_new_provenance(match.call()))
}

#' Access program scores
#' @param x A `ProgramScore`.
#' @param scale `raw` or `z`.
#' @param celltype Optional cell types.
#' @export
get_scores <- function(x, scale = c("raw", "z"), celltype = NULL) {
  validate_program_score(x); scale <- match.arg(scale); z <- if (scale == "raw") x$raw_scores else x$z_scores
  z[celltype %||% names(z)]
}

#' Access program interaction effects
#' @param x A `ProgramInteractionResult`.
#' @param celltype Optional cell types.
#' @return A standardized program-effect data frame.
#' @export
get_program_effects <- function(x, celltype = NULL) { validate_program_interaction_result(x); z <- x$effects; if (!is.null(celltype)) z <- z[z$celltype %in% celltype, , drop = FALSE]; z }
#' Access program meta-analysis results
#' @param x A `ProgramMetaResult`.
#' @param celltype Optional cell types.
#' @return A program meta-analysis data frame.
#' @export
get_program_meta <- function(x, celltype = NULL) { validate_program_meta_result(x); z <- x$results; if (!is.null(celltype)) z <- z[z$celltype %in% celltype, , drop = FALSE]; z }

#' @export
as.data.frame.ProgramScore <- function(x, row.names = NULL, optional = FALSE, ...) {
  validate_program_score(x); dplyr::bind_rows(lapply(names(x$raw_scores), function(ct) {
    z <- as.data.frame(as.table(x$raw_scores[[ct]]), stringsAsFactors = FALSE); names(z) <- c("program_id", "sample", "raw_score")
    zz <- as.vector(x$z_scores[[ct]]); z$z_score <- zz; z$celltype <- ct; z$scoring_method <- x$scoring_method; z
  }))
}
#' @export
as.data.frame.ProgramInteractionResult <- function(x, row.names = NULL, optional = FALSE, ...) get_program_effects(x)
#' @export
as.data.frame.ProgramMetaResult <- function(x, row.names = NULL, optional = FALSE, ...) get_program_meta(x)
