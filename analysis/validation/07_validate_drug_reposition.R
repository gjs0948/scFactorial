#!/usr/bin/env Rscript

study <- "GSE217160"
source("analysis/validation/helpers.R")

asgard_library <- "/home/gaojs/2_Software/miniconda3/envs/ASGARD/lib/R/library"
if (!dir.exists(asgard_library)) {
  stop("ASGARD library does not exist: ", asgard_library, ".", call. = FALSE)
}
.libPaths(c(asgard_library, .libPaths()))
if (!requireNamespace("Asgard", quietly = TRUE) ||
    !identical(as.character(utils::packageVersion("Asgard")), "1.0.0")) {
  stop("This validation requires Asgard 1.0.0.", call. = FALSE)
}
# Asgard 1.0.0 resolves packaged reference data from the attached search path.
suppressPackageStartupMessages(library(Asgard))

required_path <- function(variable, default = "") {
  path <- path.expand(Sys.getenv(variable, unset = default))
  if (!nzchar(path) || !file.exists(path)) {
    stop("Set `", variable, "` to an existing file or directory.", call. = FALSE)
  }
  path
}

map_path <- required_path(
  "SCFACTORIAL_HUMAN2MOUSE",
  "/home/gaojs/0_from_s1/5_Refdata/ensemble/human2mouse.txt"
)
reference_profiles <- required_path("SCFACTORIAL_ASGARD_REFERENCE")
gctx_paths <- list(
  gse92742 = required_path("SCFACTORIAL_GSE92742_GCTX"),
  gse70138 = required_path("SCFACTORIAL_GSE70138_GCTX")
)

analysis_path <- required_path(
  "SCFACTORIAL_DRUG_ANALYSIS",
  "results/seven_datasets_reproduction/datasets/GSE217160_scfactorial.rds"
)
analysis <- scFactorial::read_scfactorial(analysis_path)
if (is.null(analysis$design) || is.null(analysis$interaction)) {
  stop("The GSE217160 AnalysisResult must contain design and interaction stages.",
       call. = FALSE)
}
design <- analysis$design
interaction <- analysis$interaction
expected_celltypes <- c("NKT", "Macrophages", "T cells", "Monocytes")
cases <- paste0("comb_", 1:4)

map_table <- utils::read.delim(map_path, check.names = FALSE,
                               stringsAsFactors = FALSE)
map_columns <- c("Mouse gene name", "Gene name")
if (!all(map_columns %in% names(map_table))) {
  stop("Mapping file must contain: ", paste(map_columns, collapse = ", "), ".",
       call. = FALSE)
}
map_table <- map_table[
  !is.na(map_table[[map_columns[1]]]) & nzchar(map_table[[map_columns[1]]]) &
    !is.na(map_table[[map_columns[2]]]) & nzchar(map_table[[map_columns[2]]]),
  map_columns,
  drop = FALSE
]
map_table <- map_table[!duplicated(map_table[[map_columns[1]]]), , drop = FALSE]
gene_map <- stats::setNames(map_table[[map_columns[2]]], map_table[[map_columns[1]]])

if (!setequal(interaction$successful_celltypes, expected_celltypes)) {
  stop("Successful interaction cell types do not match the four expected GSE217160 cell types.",
       call. = FALSE)
}

signatures <- scFactorial:::.scf_as_asgard_signatures(
  interaction, "interaction", gene_map
)
drug <- scFactorial::run_drug_reposition(
  interaction = interaction,
  design = design,
  tissue = "skin",
  cases = cases,
  reference_profiles = reference_profiles,
  gctx_paths = gctx_paths,
  gene_map = gene_map,
  method = "ASGARD",
  connectivity = "positive",
  drug_type = "FDA",
  effect = "interaction",
  keep_raw = TRUE,
  verbose = TRUE
)
if (drug$status != "PASS") {
  errors <- if (nrow(drug$failures) > 0L) drug$failures$error else "unknown backend failure"
  stop("ASGARD failed: ", paste(errors, collapse = "; "), call. = FALSE)
}
simulation_metadata <- design$cell_metadata
simulation_metadata$cluster <- simulation_metadata$celltype
positive_simulation <- scFactorial::score_positive_simulation(
  cell_metadata = simulation_metadata,
  cluster_degs = signatures,
  cluster_drugs = drug$raw_results$identified,
  tissue = "skin",
  cases = cases,
  gctx_paths = gctx_paths,
  fda_only = TRUE,
  verbose = TRUE
)

output_dir <- validation_output_dir(study, "drug")
standard_celltype <- scFactorial:::.scf_standardize_asgard_celltype(
  drug$raw_results$identified, "skin"
)
standard_aggregate <- scFactorial:::.scf_standardize_asgard_aggregate(
  drug$raw_results$scored, names(signatures), "skin"
)
valid_probability <- function(x) {
  length(x) > 0L && all(!is.na(x) & is.finite(x) & x >= 0 & x <= 1)
}
signature_summary <- do.call(rbind, lapply(names(signatures), function(celltype) {
  original <- interaction$celltype_results[[celltype]]$effects$interaction
  mapped <- signatures[[celltype]]
  data.frame(
    celltype = celltype,
    input_genes = sum(!is.na(original$gene) & nzchar(original$gene) &
                        is.finite(original$log2_fold_change)),
    mapped_unique_genes = nrow(mapped),
    stringsAsFactors = FALSE
  )
}))

spot_checks <- vapply(names(signatures), function(celltype) {
  signature <- signatures[[celltype]]
  if (nrow(signature) == 0L) return(FALSE)
  human_gene <- rownames(signature)[[1L]]
  mouse_genes <- names(gene_map)[gene_map == human_gene]
  original <- interaction$celltype_results[[celltype]]$effects$interaction
  candidates <- original[original$gene %in% mouse_genes &
                           is.finite(original$log2_fold_change), , drop = FALSE]
  expected <- candidates$log2_fold_change[which.max(abs(candidates$log2_fold_change))]
  isTRUE(all.equal(signature[human_gene, "score"], expected, tolerance = 0))
}, logical(1))

checks <- data.frame(
  check = c(
    "expected_celltypes", "valid_cases", "signatures_nonempty",
    "signature_genes_unique", "signature_statistics_finite", "signature_spot_checks",
    "drug_contract", "fixed_parameters", "raw_getdrug_matches",
    "raw_drugscore_matches", "all_aggregate_drugs_retained", "aggregate_sort_stable",
    "probabilities_valid", "scores_finite", "positive_simulation_contract",
    "positive_direction_partition", "positive_scores_finite",
    "positive_all_drugs_retained", "positive_sort_stable", "checkpoint_roundtrip"
  ),
  passed = c(
    setequal(interaction$successful_celltypes, expected_celltypes),
    all(cases %in% design$sample_summary$sample),
    all(vapply(signatures, nrow, integer(1)) > 0L),
    all(vapply(signatures, function(x) !anyDuplicated(rownames(x)), logical(1))),
    all(vapply(signatures, function(x) all(is.finite(x$score)), logical(1))),
    all(spot_checks),
    inherits(drug, "DrugResult") && drug$status == "PASS",
    identical(drug$parameters[c("connectivity", "drug_type", "effect")],
              list(connectivity = "positive", drug_type = "FDA", effect = "interaction")),
    isTRUE(all.equal(drug$celltype_results, standard_celltype,
                     tolerance = 0, check.attributes = TRUE)),
    isTRUE(all.equal(drug$aggregate_results, standard_aggregate,
                     tolerance = 0, check.attributes = TRUE)),
    nrow(drug$aggregate_results) > 0L &&
      nrow(drug$aggregate_results) == nrow(as.data.frame(drug$raw_results$scored)),
    identical(drug$aggregate_results$drug, standard_aggregate$drug),
    valid_probability(drug$celltype_results$p_value) &&
      valid_probability(drug$celltype_results$fdr) &&
      valid_probability(drug$aggregate_results$p_value) &&
      valid_probability(drug$aggregate_results$fdr),
    all(is.finite(drug$aggregate_results$therapeutic_score)),
    inherits(positive_simulation, "PositiveSimulationScore") &&
      nrow(positive_simulation$celltype_results) > 0L &&
      nrow(positive_simulation$aggregate_results) > 0L,
    all(with(
      positive_simulation$celltype_results,
      same_direction_genes + reverse_direction_genes + zero_response_genes ==
        overlapping_genes
    )),
    all(is.finite(
      positive_simulation$aggregate_results$positive_simulation_score
    )),
    setequal(
      make.names(positive_simulation$aggregate_results$drug, unique = TRUE),
      make.names(drug$aggregate_results$drug, unique = TRUE)
    ),
    identical(
      positive_simulation$aggregate_results$drug,
      positive_simulation$aggregate_results$drug[order(
        -positive_simulation$aggregate_results$positive_simulation_score,
        positive_simulation$aggregate_results$combined_fdr,
        positive_simulation$aggregate_results$drug,
        na.last = TRUE
      )]
    ),
    TRUE
  ),
  stringsAsFactors = FALSE
)

analysis_with_drug <- scFactorial::add_analysis_stage(analysis, drug)
checkpoint <- file.path(output_dir, "analysis_with_drug.rds")
scFactorial::save_scfactorial(analysis_with_drug, checkpoint)
restored <- scFactorial::read_scfactorial(checkpoint)
checks$passed[checks$check == "checkpoint_roundtrip"] <-
  inherits(restored, "AnalysisResult") && inherits(restored$drug, "DrugResult") &&
  identical(restored$drug$aggregate_results, drug$aggregate_results)

saveRDS(drug, file.path(output_dir, "drug_result.rds"))
saveRDS(positive_simulation,
        file.path(output_dir, "positive_simulation_result.rds"))
utils::write.csv(drug$celltype_results,
                 file.path(output_dir, "celltype_drug_candidates.csv"), row.names = FALSE)
utils::write.csv(drug$aggregate_results,
                 file.path(output_dir, "aggregate_drug_candidates.csv"), row.names = FALSE)
utils::write.csv(
  positive_simulation$celltype_results,
  file.path(output_dir, "positive_simulation_celltype.csv"),
  row.names = FALSE
)
utils::write.csv(
  positive_simulation$aggregate_results,
  file.path(output_dir, "positive_simulation_aggregate.csv"),
  row.names = FALSE
)
utils::write.csv(signature_summary,
                 file.path(output_dir, "drug_signature_summary.csv"), row.names = FALSE)
summary <- data.frame(
  study = study,
  status = drug$status,
  asgard_version = as.character(utils::packageVersion("Asgard")),
  connectivity = drug$parameters$connectivity,
  drug_type = drug$parameters$drug_type,
  effect = drug$parameters$effect,
  tissue = drug$context$tissue,
  cases = paste(drug$context$cases, collapse = ","),
  celltypes = length(signatures),
  celltype_candidates = nrow(drug$celltype_results),
  aggregate_candidates = nrow(drug$aggregate_results),
  positive_simulation_candidates = nrow(positive_simulation$aggregate_results),
  scoring_interpretation = drug$context$scoring_interpretation,
  stringsAsFactors = FALSE
)
utils::write.csv(summary, file.path(output_dir, "drug_summary.csv"), row.names = FALSE)
utils::write.csv(checks, file.path(output_dir, "drug_checks.csv"), row.names = FALSE)
utils::capture.output(utils::sessionInfo(), file = file.path(output_dir, "session_info.txt"))
if (!all(checks$passed)) {
  stop("Drug validation failed: ", paste(checks$check[!checks$passed], collapse = ", "),
       ".", call. = FALSE)
}
message("Drug validation passed for ", study, ". Results written to ", output_dir)
