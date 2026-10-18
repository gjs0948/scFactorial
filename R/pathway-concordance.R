#' Compare study-level pathway enrichment results
#'
#' This function summarizes NES directions and pairwise leading-edge overlap.
#' It is deliberately descriptive: NES values are not treated as effect sizes
#' with a common standard error and are not meta-analyzed.
#'
#' @param enrichments A uniquely named list of study-level `EnrichmentResult`
#'   objects generated from `InteractionResult` objects.
#' @param min_studies Minimum studies required for a cell-type/pathway stratum.
#' @param fdr_cutoff Study-level FDR threshold used only to count significant
#'   studies.
#' @return A `PathwayConcordanceResult` with study-level results, pathway-level
#'   direction summaries, and pairwise leading-edge overlap.
#' @export
compare_study_enrichment <- function(
    enrichments,
    min_studies = 2L,
    fdr_cutoff = 0.05) {
  .scf_assert_named_list(enrichments, "enrichments")
  if (length(enrichments) < 2L || anyDuplicated(names(enrichments))) {
    .scf_stop("`enrichments` must contain at least two uniquely named studies.")
  }
  .scf_assert_scalar(min_studies, "min_studies", "numeric")
  .scf_assert_scalar(fdr_cutoff, "fdr_cutoff", "numeric")
  if (min_studies < 2 || min_studies %% 1 != 0) {
    .scf_stop("`min_studies` must be an integer greater than or equal to 2.")
  }
  if (fdr_cutoff <= 0 || fdr_cutoff > 1) {
    .scf_stop("`fdr_cutoff` must be in (0, 1].")
  }
  rows <- list()
  for (study in names(enrichments)) {
    enrichment <- enrichments[[study]]
    if (!inherits(enrichment, "EnrichmentResult")) {
      .scf_stop("Study `", study, "` is not an EnrichmentResult object.")
    }
    validate_enrichment_result(enrichment)
    if (!identical(enrichment$source$class, "InteractionResult")) {
      .scf_stop(
        "Study `", study, "` does not contain single-study InteractionResult enrichment."
      )
    }
    rows[[study]] <- lapply(names(enrichment$results), function(celltype) {
      table <- enrichment$results[[celltype]]
      data.frame(
        study = study,
        celltype = celltype,
        pathway = table$pathway,
        nes = table$nes,
        fdr = table$fdr,
        leading_edge = I(lapply(table$leading_edge, function(x) unique(as.character(x)))),
        stringsAsFactors = FALSE
      )
    })
  }
  study_results <- dplyr::bind_rows(unlist(rows, recursive = FALSE))
  if (nrow(study_results) == 0L) {
    .scf_stop("No study-level pathway results are available for comparison.")
  }
  key <- interaction(
    study_results$celltype,
    study_results$pathway,
    drop = TRUE,
    lex.order = TRUE
  )
  groups <- split(seq_len(nrow(study_results)), key)
  summaries <- list()
  overlaps <- list()
  for (group_name in names(groups)) {
    d <- study_results[groups[[group_name]], , drop = FALSE]
    d <- d[!duplicated(d$study), , drop = FALSE]
    if (nrow(d) < min_studies) next
    positive <- sum(d$nes > 0, na.rm = TRUE)
    negative <- sum(d$nes < 0, na.rm = TRUE)
    nonzero <- positive + negative
    summaries[[group_name]] <- data.frame(
      celltype = d$celltype[[1L]],
      pathway = d$pathway[[1L]],
      n_studies = nrow(d),
      n_positive = positive,
      n_negative = negative,
      direction_consistency = if (nonzero > 0L) max(positive, negative) / nonzero else NA_real_,
      consensus_direction = if (positive > negative) "Activated" else if (negative > positive) "Suppressed" else "Mixed",
      n_fdr_significant = sum(is.finite(d$fdr) & d$fdr < fdr_cutoff),
      mean_nes_descriptive = mean(d$nes, na.rm = TRUE),
      median_nes_descriptive = stats::median(d$nes, na.rm = TRUE),
      inference_scope = "descriptive_only_no_nes_meta",
      stringsAsFactors = FALSE
    )
    pairs <- utils::combn(seq_len(nrow(d)), 2L)
    overlaps[[group_name]] <- lapply(seq_len(ncol(pairs)), function(j) {
      a <- pairs[1L, j]
      b <- pairs[2L, j]
      genes_a <- unique(d$leading_edge[[a]])
      genes_b <- unique(d$leading_edge[[b]])
      shared <- intersect(genes_a, genes_b)
      union_genes <- union(genes_a, genes_b)
      minimum_size <- min(length(genes_a), length(genes_b))
      data.frame(
        celltype = d$celltype[[1L]],
        pathway = d$pathway[[1L]],
        study_a = d$study[[a]],
        study_b = d$study[[b]],
        leading_edge_size_a = length(genes_a),
        leading_edge_size_b = length(genes_b),
        n_shared = length(shared),
        jaccard = if (length(union_genes)) length(shared) / length(union_genes) else NA_real_,
        overlap_coefficient = if (minimum_size) length(shared) / minimum_size else NA_real_,
        shared_genes = I(list(shared)),
        stringsAsFactors = FALSE
      )
    })
  }
  pathway_summary <- dplyr::bind_rows(summaries)
  leading_edge_overlap <- dplyr::bind_rows(unlist(overlaps, recursive = FALSE))
  if (ncol(pathway_summary) == 0L) {
    pathway_summary <- data.frame(
      celltype = character(), pathway = character(), n_studies = integer(),
      n_positive = integer(), n_negative = integer(),
      direction_consistency = numeric(), consensus_direction = character(),
      n_fdr_significant = integer(), mean_nes_descriptive = numeric(),
      median_nes_descriptive = numeric(), inference_scope = character(),
      stringsAsFactors = FALSE
    )
  }
  if (ncol(leading_edge_overlap) == 0L) {
    leading_edge_overlap <- data.frame(
      celltype = character(), pathway = character(), study_a = character(),
      study_b = character(), leading_edge_size_a = integer(),
      leading_edge_size_b = integer(), n_shared = integer(), jaccard = numeric(),
      overlap_coefficient = numeric(), shared_genes = I(list()),
      stringsAsFactors = FALSE
    )
  }
  .new_pathway_concordance_result(
    study_results = study_results,
    pathway_summary = pathway_summary,
    leading_edge_overlap = leading_edge_overlap,
    parameters = list(
      min_studies = as.integer(min_studies),
      fdr_cutoff = fdr_cutoff,
      inference_scope = "descriptive_only_no_nes_meta"
    ),
    provenance = .scf_new_provenance(match.call())
  )
}

#' Extract pathway concordance results
#'
#' @param x A `PathwayConcordanceResult`.
#' @param component Return the pathway summary, pairwise leading-edge overlap,
#'   or underlying study-level results.
#' @return The requested data frame.
#' @export
get_pathway_concordance <- function(
    x,
    component = c("summary", "leading_edge_overlap", "study_results")) {
  validate_pathway_concordance_result(x)
  component <- match.arg(component)
  switch(
    component,
    summary = x$pathway_summary,
    leading_edge_overlap = x$leading_edge_overlap,
    study_results = x$study_results
  )
}

#' @export
as.data.frame.PathwayConcordanceResult <- function(
    x, row.names = NULL, optional = FALSE, ...) {
  get_pathway_concordance(x, component = "summary")
}
