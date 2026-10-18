#!/usr/bin/env Rscript

# Seven-study analysis using the public scFactorial API.
# Run from the package root with scFactorial and its dependencies installed.
# Current-schema per-study checkpoints are resumed automatically. Set
# SCFACTORIAL_SEVEN_OUTPUT_DIR to use a different isolated output directory.

options(stringsAsFactors = FALSE)

required_packages <- c(
  "scFactorial", "Seurat", "DESeq2", "fgsea", "metafor", "msigdbr",
  "BiocParallel"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop("Missing package(s): ", paste(missing_packages, collapse = ", "), call. = FALSE)
}
suppressPackageStartupMessages(library(scFactorial))

# Configuration ---------------------------------------------------------------

dataset_paths <- c(
  GSE167192 = "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset_backup/GSE167192/rds/aggr_seurat.rds",
  GSE180296 = "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset_backup/GSE180296/rds/aggr_seurat.rds",
  GSE207029 = "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset_backup/GSE207029/rds/aggr_seurat.rds",
  GSE217160 = "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset/GSE217160/rds/aggr_seurat.rds",
  GSE264426 = "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset/GSE264426/rds/aggr_seurat.rds",
  GSE295974 = "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset_backup/GSE295974/rds/aggr_seurat.rds",
  GSE300712 = "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset_backup/GSE300712/rds/aggr_seurat.rds"
)
immport_path <- "~/0_from_s1/5_Refdata/gene_set/ImmPort/mouse_filter_gene_list_list.rds"
output_dir <- Sys.getenv(
  "SCFACTORIAL_SEVEN_OUTPUT_DIR",
  unset = "results/seven_datasets_reproduction"
)

sample_col <- "sample"
celltype_col <- "ImmGenData_labels_major"
source_condition_col <- "sample"
assay <- "RNA"
min_cells_per_sample <- 50L
min_total_cells <- 200L
min_count <- 10L
deseq_alpha <- 0.05
min_studies <- 3L
gsea_min_size <- 10L
gsea_max_size <- 500L
resume <- !tolower(Sys.getenv("SCFACTORIAL_RESUME", unset = "true")) %in%
  c("false", "0", "no")
enrichment_seed <- 1L

dataset_paths <- stats::setNames(path.expand(unname(dataset_paths)), names(dataset_paths))
immport_path <- path.expand(immport_path)
if (length(dataset_paths) != 7L || is.null(names(dataset_paths)) ||
    anyDuplicated(names(dataset_paths))) {
  stop("`dataset_paths` must contain exactly seven uniquely named studies.", call. = FALSE)
}
missing_inputs <- dataset_paths[!file.exists(dataset_paths)]
if (!file.exists(immport_path)) missing_inputs <- c(missing_inputs, ImmPort = immport_path)
if (length(missing_inputs) > 0L) {
  stop("Input file(s) not found:\n", paste(missing_inputs, collapse = "\n"), call. = FALSE)
}
dir.create(file.path(output_dir, "datasets"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "meta"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "logs"), recursive = TRUE, showWarnings = FALSE)

# Gene sets -------------------------------------------------------------------

message("Loading Hallmark and ImmPort gene sets.")
hallmark_table <- msigdbr::msigdbr(
  db_species = "MM", species = "Mus musculus", collection = "MH"
)
hallmark <- split(hallmark_table$gene_symbol, hallmark_table$gs_name)
immport <- readRDS(immport_path)
gene_sets <- c(
  stats::setNames(hallmark, paste0("Hallmark::", names(hallmark))),
  stats::setNames(immport, paste0("ImmPort::", names(immport)))
)

# Dataset-specific input normalization ----------------------------------------

infer_condition <- function(x) {
  x <- as.character(x)
  output <- rep(NA_character_, length(x))
  output[grepl("^(control|ctrl)", x, ignore.case = TRUE)] <- "Control"
  output[grepl("^ICB", x, ignore.case = TRUE)] <- "ConditionA"
  output[grepl("^(drug|partner)", x, ignore.case = TRUE)] <- "ConditionB"
  output[grepl("^(comb|combo|combination)", x, ignore.case = TRUE)] <- "Combination"
  unknown <- sort(unique(x[is.na(output)]))
  if (length(unknown) > 0L) {
    stop("Cannot infer condition for: ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  output
}

run_one_study <- function(study, path) {
  checkpoint <- file.path(output_dir, "datasets", paste0(study, "_scfactorial.rds"))
  if (resume && file.exists(checkpoint)) {
    existing <- tryCatch(read_scfactorial(checkpoint), error = function(error) NULL)
    current_gsea <- inherits(existing, "AnalysisResult") &&
      inherits(existing$enrichment, "EnrichmentResult") &&
      identical(existing$enrichment$source$class, "InteractionResult") &&
      identical(
        existing$enrichment$source$ranking_statistic,
        "deseq2_wald_statistic"
      )
    if (current_gsea) {
      message("[", study, "] Loading current-schema checkpoint.")
      return(existing)
    }
    can_refresh_gsea <- inherits(existing, "AnalysisResult") &&
      inherits(existing$interaction, "InteractionResult") &&
      identical(existing$interaction$method, "DESeq2") &&
      existing$interaction$status != "FAIL"
    if (can_refresh_gsea) {
      refreshed <- tryCatch(
        run_enrichment(
          existing$interaction,
          gene_sets = gene_sets,
          min_size = gsea_min_size,
          max_size = gsea_max_size,
          fgsea_args = list(BPPARAM = BiocParallel::SerialParam()),
          seed = enrichment_seed
        ),
        error = function(error) error
      )
      if (!inherits(refreshed, "error")) {
        existing <- add_analysis_stage(existing, refreshed, overwrite = TRUE)
        save_scfactorial(existing, checkpoint, compress = FALSE)
        message(
          "[", study,
          "] Refreshed GSEA checkpoint with DESeq2 Wald-statistic ranking."
        )
        return(existing)
      }
      message(
        "[", study, "] Checkpoint-only GSEA refresh failed: ",
        conditionMessage(refreshed), ". Re-running the study."
      )
    }
    message(
      "[", study,
      "] Ignoring checkpoint without current directional GSEA ranking provenance."
    )
  }

  message("[", study, "] Reading Seurat object.")
  seu <- readRDS(path)
  metadata <- seu[[]]
  if (!source_condition_col %in% names(metadata)) {
    stop("[", study, "] Missing source condition column: ", source_condition_col)
  }
  seu$condition <- infer_condition(metadata[[source_condition_col]])

  result <- run_scfactorial(
    seu,
    sample_col = sample_col,
    condition_col = "condition",
    celltype_col = celltype_col,
    assay = assay,
    min_cells_per_sample = min_cells_per_sample,
    min_total_cells = min_total_cells,
    min_count = min_count,
    alpha = deseq_alpha,
    gene_sets = gene_sets,
    min_size = gsea_min_size,
    max_size = gsea_max_size,
    fgsea_args = list(BPPARAM = BiocParallel::SerialParam()),
    enrichment_seed = enrichment_seed
  )
  save_scfactorial(result, checkpoint, compress = FALSE)
  message("[", study, "] Saved checkpoint with status ", result$status, ".")
  result
}

# Single-study analyses --------------------------------------------------------

dataset_results <- list()
dataset_errors <- list()
for (study in names(dataset_paths)) {
  result <- tryCatch(
    run_one_study(study, dataset_paths[[study]]),
    error = function(error) error
  )
  if (inherits(result, "error")) {
    dataset_errors[[study]] <- data.frame(
      study = study,
      stage = "single_study",
      error = conditionMessage(result),
      stringsAsFactors = FALSE
    )
    message("[", study, "] Failed: ", conditionMessage(result))
  } else {
    dataset_results[[study]] <- result
  }
  gc(verbose = FALSE)
}
dataset_errors <- if (length(dataset_errors) > 0L) {
  dplyr::bind_rows(dataset_errors)
} else {
  data.frame(study = character(), stage = character(), error = character())
}
interaction_results <- lapply(dataset_results, `[[`, "interaction")
usable <- !vapply(interaction_results, is.null, logical(1)) &
  vapply(interaction_results, function(x) !is.null(x) && x$status != "FAIL", logical(1))
interaction_results <- interaction_results[usable]
if (length(interaction_results) < min_studies) {
  stop("Fewer than ", min_studies, " studies produced usable interaction results.", call. = FALSE)
}

# Cross-study Meta and enrichment ---------------------------------------------

meta <- meta_interaction(
  interaction_results,
  min_studies = min_studies,
  p_adjust_method = "BH"
)
save_scfactorial(meta, file.path(output_dir, "meta_result.rds"), compress = FALSE)

meta_enrichment <- if (meta$status != "FAIL") {
  run_enrichment(
    meta,
    gene_sets = gene_sets,
    min_size = gsea_min_size,
    max_size = gsea_max_size,
    fgsea_args = list(BPPARAM = BiocParallel::SerialParam()),
    seed = enrichment_seed
  )
} else {
  NULL
}
if (!is.null(meta_enrichment)) {
  save_scfactorial(
    meta_enrichment,
    file.path(output_dir, "meta_enrichment.rds"),
    compress = FALSE
  )
}

study_enrichments <- lapply(dataset_results, `[[`, "enrichment")
study_enrichments <- study_enrichments[
  !vapply(study_enrichments, is.null, logical(1)) &
    vapply(study_enrichments, function(x) !is.null(x) && x$status != "FAIL", logical(1))
]
pathway_concordance <- if (length(study_enrichments) >= 2L) {
  compare_study_enrichment(
    study_enrichments,
    min_studies = 2L,
    fdr_cutoff = 0.05
  )
} else {
  NULL
}
if (!is.null(pathway_concordance)) {
  save_scfactorial(
    pathway_concordance,
    file.path(output_dir, "pathway_concordance.rds"),
    compress = FALSE
  )
  utils::write.csv(
    get_pathway_concordance(pathway_concordance, "summary"),
    file.path(output_dir, "pathway_direction_concordance.csv"),
    row.names = FALSE
  )
  utils::write.csv(
    transform(
      get_pathway_concordance(pathway_concordance, "leading_edge_overlap"),
      shared_genes = vapply(
        shared_genes, paste, FUN.VALUE = character(1), collapse = ";"
      )
    ),
    file.path(output_dir, "pathway_leading_edge_overlap.csv"),
    row.names = FALSE
  )
}

utils::write.csv(
  meta$celltype_availability,
  file.path(output_dir, "celltype_availability.csv"),
  row.names = FALSE
)
for (celltype in names(meta$celltype_results)) {
  safe_name <- gsub("[^A-Za-z0-9_.-]+", "_", celltype)
  utils::write.csv(
    meta$celltype_results[[celltype]]$summary,
    file.path(output_dir, "meta", paste0(safe_name, "_meta.csv")),
    row.names = FALSE
  )
}

dataset_summary <- data.frame(
  study = names(dataset_paths),
  completed = names(dataset_paths) %in% names(dataset_results),
  status = vapply(names(dataset_paths), function(study) {
    if (!study %in% names(dataset_results)) return("FAIL")
    dataset_results[[study]]$status
  }, character(1)),
  retained_celltypes = vapply(names(dataset_paths), function(study) {
    if (!study %in% names(dataset_results) || is.null(dataset_results[[study]]$pseudobulk)) return(0L)
    length(dataset_results[[study]]$pseudobulk$retained_celltypes)
  }, integer(1)),
  modeled_celltypes = vapply(names(dataset_paths), function(study) {
    if (!study %in% names(dataset_results) || is.null(dataset_results[[study]]$interaction)) return(0L)
    length(dataset_results[[study]]$interaction$successful_celltypes)
  }, integer(1)),
  stringsAsFactors = FALSE
)
utils::write.csv(dataset_summary, file.path(output_dir, "dataset_summary.csv"), row.names = FALSE)
utils::write.csv(dataset_errors, file.path(output_dir, "dataset_failures.csv"), row.names = FALSE)
utils::write.csv(meta$failures, file.path(output_dir, "meta_failures.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(output_dir, "session_info.txt"))
saveRDS(
  list(
    dataset_files = stats::setNames(
      file.path(output_dir, "datasets", paste0(names(dataset_results), "_scfactorial.rds")),
      names(dataset_results)
    ),
    dataset_summary = dataset_summary,
    dataset_failures = dataset_errors,
    celltype_availability = meta$celltype_availability,
    meta_file = file.path(output_dir, "meta_result.rds"),
    meta_enrichment_file = if (is.null(meta_enrichment)) NULL else file.path(output_dir, "meta_enrichment.rds"),
    pathway_concordance_file = if (is.null(pathway_concordance)) NULL else file.path(output_dir, "pathway_concordance.rds")
  ),
  file.path(output_dir, "seven_dataset_manifest.rds")
)

dataset_failure_count <- sum(!dataset_summary$completed | dataset_summary$status == "FAIL")
message(
  "Completed seven-study analysis: ", length(meta$celltype_results),
  " successful and ", nrow(meta$failures), " failed Meta cell type(s); ",
  dataset_failure_count, " study dataset(s) lacked usable interaction results. Results: ",
  normalizePath(output_dir, mustWork = FALSE)
)
