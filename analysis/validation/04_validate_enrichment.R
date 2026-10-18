#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
study <- if (length(args) >= 1L) args[[1L]] else stop("Usage: Rscript analysis/validation/04_validate_enrichment.R <study>", call. = FALSE)

source("analysis/validation/helpers.R")
output_dir <- validation_output_dir(study, "enrichment")
interaction <- load_validation_artifact(study, "interaction")
celltype <- interaction$successful_celltypes[[1L]]
expected_rank <- scFactorial:::.scf_rank_table(
  interaction$celltype_results[[celltype]]$effects$interaction,
  "statistic"
)
gene_sets <- validation_gene_sets(expected_rank)
seed <- as.integer(Sys.getenv("SCFACTORIAL_SEED", unset = "1"))

set.seed(9182L)
rng_before <- .Random.seed
first <- scFactorial::run_enrichment(
  interaction,
  gene_sets = gene_sets,
  min_size = 10L,
  max_size = 100L,
  fgsea_args = list(BPPARAM = BiocParallel::SerialParam()),
  seed = seed,
  verbose = FALSE
)
rng_restored <- identical(.Random.seed, rng_before)
second <- scFactorial::run_enrichment(
  interaction,
  gene_sets = gene_sets,
  min_size = 10L,
  max_size = 100L,
  fgsea_args = list(BPPARAM = BiocParallel::SerialParam()),
  seed = seed,
  verbose = FALSE
)

all_tables <- first$results
probabilities_ok <- all(vapply(all_tables, function(x) {
  all(is.na(x$p_value) | x$p_value >= 0 & x$p_value <= 1) &&
    all(is.na(x$fdr) | x$fdr >= 0 & x$fdr <= 1) &&
    all(is.finite(x$nes))
}, logical(1)))
leading_edges_ok <- all(vapply(all_tables, function(x) {
  all(vapply(x$leading_edge, function(genes) is.character(genes) && all(genes %in% names(first$ranked_statistics[[celltype]])), logical(1)))
}, logical(1)))

checks <- data.frame(
  check = c(
    "object_status", "interaction_ranking", "probability_ranges",
    "leading_edges", "pathway_size_filter", "same_seed_reproducible",
    "rng_state_restored", "source_contract"
  ),
  passed = c(
    first$status %in% c("PASS", "PARTIAL"),
    identical(first$ranked_statistics[[celltype]], expected_rank),
    probabilities_ok,
    leading_edges_ok,
    all(vapply(all_tables, function(x) all(x$pathway_size >= 10L & x$pathway_size <= 100L), logical(1))),
    isTRUE(all.equal(first$results, second$results, tolerance = 0, check.attributes = TRUE)),
    rng_restored,
    identical(
      first$source,
      list(
        class = "InteractionResult",
        effect = "interaction",
        ranking_statistic = "deseq2_wald_statistic"
      )
    )
  ),
  stringsAsFactors = FALSE
)
summary <- data.frame(
  study = study,
  status = first$status,
  successful_celltypes = length(first$results),
  failed_celltypes = nrow(first$failures),
  pathways_supplied = length(gene_sets),
  seed = seed,
  stringsAsFactors = FALSE
)

write_validation_artifacts(output_dir, "enrichment", first, summary)
write_validation_checks(output_dir, "enrichment", checks)
message("Enrichment validation passed for ", study, ". Results written to ", output_dir)
