#' Run gene-set enrichment analysis
#'
#' @param x An InteractionResult or MetaResult object.
#' @param ... Arguments passed to the class-specific method.
#'
#' @return An EnrichmentResult object.
#' @export
run_enrichment <- function(x, ...) {
  UseMethod("run_enrichment")
}

#' @export
run_enrichment.default <- function(x, ...) {
  .scf_stop("`x` must be an InteractionResult or MetaResult object.")
}

#' @param gene_sets A named list of character gene vectors.
#' @param method Enrichment method. Version 0.1 supports `GSEA`.
#' @param effect Effect to rank.
#' @param ranking_statistic Gene-level statistic used for single-study
#'   pre-ranked GSEA. `"auto"` uses the DESeq2 Wald statistic or, for a
#'   one-degree-of-freedom edgeR quasi-likelihood F test,
#'   `sign(logFC) * sqrt(F)`. `"effect"` retains log2-fold-change ranking.
#' @param min_size Minimum pathway size.
#' @param max_size Maximum pathway size.
#' @param fgsea_args Additional named arguments passed to [fgsea::fgsea()].
#' @param seed Integer random seed. The calling RNG state is restored on exit.
#' @param verbose Emit progress messages.
#' @rdname run_enrichment
#' @export
run_enrichment.InteractionResult <- function(
    x,
    gene_sets,
    method = "GSEA",
    effect = c("interaction", "main_a", "main_b"),
    ranking_statistic = c("auto", "effect", "test_statistic"),
    min_size = 10L,
    max_size = 500L,
    fgsea_args = list(),
    seed = 1L,
    verbose = TRUE,
    ...) {
  validate_interaction_result(x)
  effect <- match.arg(effect)
  ranking_statistic <- match.arg(ranking_statistic)
  ranking <- lapply(
    x$successful_celltypes,
    function(celltype) .scf_interaction_rank(
      x$celltype_results[[celltype]]$effects[[effect]],
      method = x$method,
      ranking_statistic = ranking_statistic
    )
  )
  ranked <- lapply(ranking, `[[`, "statistics")
  names(ranked) <- x$successful_celltypes
  resolved <- unique(vapply(ranking, `[[`, character(1), "statistic_name"))
  .scf_run_enrichment(
    ranked,
    gene_sets,
    method,
    min_size,
    max_size,
    fgsea_args,
    seed,
    verbose,
    source = list(
      class = "InteractionResult",
      effect = effect,
      ranking_statistic = if (length(resolved) == 1L) resolved else resolved
    ),
    call = match.call()
  )
}

#' @param gene_sets A named list of character gene vectors.
#' @param method Enrichment method. Version 0.1 supports `GSEA`.
#' @param min_size Minimum pathway size.
#' @param max_size Maximum pathway size.
#' @param fgsea_args Additional named arguments passed to [fgsea::fgsea()].
#' @param verbose Emit progress messages.
#' @rdname run_enrichment
#' @export
run_enrichment.MetaResult <- function(
    x,
    gene_sets,
    method = "GSEA",
    min_size = 10L,
    max_size = 500L,
    fgsea_args = list(),
    seed = 1L,
    verbose = TRUE,
    ...) {
  validate_meta_result(x)
  ranked <- lapply(
    names(x$celltype_results),
    function(celltype) .scf_rank_table(
      x$celltype_results[[celltype]]$summary,
      "consensus_effect"
    )
  )
  names(ranked) <- names(x$celltype_results)
  .scf_run_enrichment(
    ranked,
    gene_sets,
    method,
    min_size,
    max_size,
    fgsea_args,
    seed,
    verbose,
    source = list(class = "MetaResult", effect = "consensus_effect"),
    call = match.call()
  )
}

.scf_run_enrichment <- function(
    ranked,
    gene_sets,
    method,
    min_size,
    max_size,
    fgsea_args,
    seed,
    verbose,
    source,
    call) {
  if (!identical(method, "GSEA")) {
    .scf_stop("Version 0.1 supports only `method = \"GSEA\"`.")
  }
  .scf_validate_gene_sets(gene_sets)
  .scf_assert_scalar(min_size, "min_size", "numeric")
  .scf_assert_scalar(max_size, "max_size", "numeric")
  .scf_assert_scalar(verbose, "verbose", "logical")
  .scf_assert_scalar(seed, "seed", "numeric")
  if (min_size < 1 || max_size < min_size || min_size %% 1 != 0 ||
      max_size %% 1 != 0) {
    .scf_stop("`min_size` and `max_size` must be positive integers with `min_size <= max_size`.")
  }
  if (seed < 0 || seed > .Machine$integer.max || seed %% 1 != 0) {
    .scf_stop("`seed` must be one non-negative integer.")
  }
  .scf_require_namespace("fgsea")
  if (!is.list(fgsea_args) || (length(fgsea_args) > 0L && is.null(names(fgsea_args)))) {
    .scf_stop("`fgsea_args` must be a named list.")
  }
  protected <- intersect(names(fgsea_args), c("pathways", "stats", "minSize", "maxSize"))
  if (length(protected) > 0L) {
    .scf_stop("`fgsea_args` cannot override: ", paste(protected, collapse = ", "), ".")
  }
  results <- list()
  failures <- list()
  usable_ranked <- list()
  had_rng_state <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_rng_state) rng_state <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    if (had_rng_state) {
      assign(".Random.seed", rng_state, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(as.integer(seed))
  for (celltype in names(ranked)) {
    if (verbose) message("Running GSEA: ", celltype)
    result <- tryCatch(
      do.call(
        fgsea::fgsea,
        c(
          list(
            pathways = gene_sets,
            stats = ranked[[celltype]],
            minSize = min_size,
            maxSize = max_size
          ),
          fgsea_args
        )
      ),
      error = function(error) error
    )
    if (inherits(result, "error")) {
      failures[[celltype]] <- data.frame(
        celltype = celltype,
        stage = "enrichment",
        error = conditionMessage(result),
        stringsAsFactors = FALSE
      )
    } else {
      results[[celltype]] <- .scf_standardize_fgsea(result)
      usable_ranked[[celltype]] <- ranked[[celltype]]
    }
  }
  .new_enrichment_result(
    method = method,
    source = source,
    results = results,
    ranked_statistics = usable_ranked,
    gene_set_summary = data.frame(
      pathway = names(gene_sets),
      pathway_size = vapply(gene_sets, length, integer(1)),
      stringsAsFactors = FALSE
    ),
    failures = if (length(failures) > 0L) .scf_bind_rows(failures) else .scf_empty_failures(),
    parameters = list(
      method = method,
      min_size = as.integer(min_size),
      max_size = as.integer(max_size),
      seed = as.integer(seed),
      fgsea_args = fgsea_args
    ),
    provenance = .scf_new_provenance(call)
  )
}

.scf_validate_gene_sets <- function(gene_sets) {
  .scf_assert_named_list(gene_sets, "gene_sets")
  valid <- vapply(gene_sets, is.character, logical(1))
  if (!all(valid)) {
    .scf_stop("Every gene set must be a character vector.")
  }
  invisible(gene_sets)
}

.scf_rank_table <- function(table, score_column) {
  .scf_assert_columns(table, c("gene", score_column), "result table")
  genes <- as.character(table$gene)
  scores <- as.numeric(table[[score_column]])
  keep <- !is.na(genes) & nzchar(genes) & is.finite(scores) & !duplicated(genes)
  output <- scores[keep]
  names(output) <- genes[keep]
  output <- sort(output, decreasing = TRUE)
  if (length(output) == 0L) {
    .scf_stop("No finite gene-level statistics are available for enrichment.")
  }
  output
}

.scf_interaction_rank <- function(
    table,
    method,
    ranking_statistic = c("auto", "effect", "test_statistic")) {
  ranking_statistic <- match.arg(ranking_statistic)
  .scf_assert_scalar(method, "method", "character")
  if (!method %in% c("DESeq2", "edgeR")) {
    .scf_stop("Unsupported interaction method for GSEA ranking: ", method, ".")
  }
  if (identical(ranking_statistic, "effect")) {
    return(list(
      statistics = .scf_rank_table(table, "log2_fold_change"),
      statistic_name = "log2_fold_change"
    ))
  }
  .scf_assert_columns(table, c("gene", "statistic"), "interaction result table")
  if (identical(method, "DESeq2")) {
    return(list(
      statistics = .scf_rank_table(table, "statistic"),
      statistic_name = "deseq2_wald_statistic"
    ))
  }
  .scf_assert_columns(
    table,
    c("gene", "log2_fold_change", "statistic", "test_df"),
    "edgeR interaction result table"
  )
  test_df <- unique(table$test_df[!is.na(table$test_df)])
  if (length(test_df) != 1L || !isTRUE(all.equal(as.numeric(test_df), 1))) {
    .scf_stop(
      "Signed sqrt(F) ranking is valid only for a one-degree-of-freedom edgeR test. ",
      "Re-fit a one-degree-of-freedom contrast or provide another directional statistic."
    )
  }
  temporary <- data.frame(
    gene = table$gene,
    signed_sqrt_f = sign(table$log2_fold_change) * sqrt(table$statistic),
    stringsAsFactors = FALSE
  )
  list(
    statistics = .scf_rank_table(temporary, "signed_sqrt_f"),
    statistic_name = "edger_signed_sqrt_f"
  )
}

.scf_standardize_fgsea <- function(result) {
  result <- as.data.frame(result)
  .scf_assert_columns(
    result,
    c("pathway", "ES", "NES", "pval", "padj", "size", "leadingEdge"),
    "fgsea result"
  )
  data.frame(
    pathway = as.character(result$pathway),
    es = result$ES,
    nes = result$NES,
    p_value = result$pval,
    fdr = result$padj,
    pathway_size = result$size,
    leading_edge = I(result$leadingEdge),
    stringsAsFactors = FALSE
  )
}

# Internal compatibility helpers used by the conservation module.
make_ranked_gene_list <- function(result_table, gene_col = "gene", score_col = "log2FoldChange") {
  .scf_assert_columns(result_table, c(gene_col, score_col), "result_table")
  temporary <- data.frame(gene = result_table[[gene_col]], score = result_table[[score_col]])
  .scf_rank_table(temporary, "score")
}

run_fgsea_collection <- function(pathways, stats, min_size = 10, max_size = 500, ...) {
  .scf_require_namespace("fgsea")
  as.data.frame(fgsea::fgsea(
    pathways = pathways,
    stats = stats,
    minSize = min_size,
    maxSize = max_size,
    ...
  ))
}
