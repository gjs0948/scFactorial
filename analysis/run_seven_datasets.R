#!/usr/bin/env Rscript

# Seven-study analysis using the public scFactorial API.
# Run from the package root after installing all Bioconductor dependencies.

options(stringsAsFactors = FALSE)

required_packages <- c(
  "devtools", "Seurat", "DESeq2", "fgsea", "metafor", "msigdbr"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop("Missing package(s): ", paste(missing_packages, collapse = ", "), call. = FALSE)
}
devtools::load_all(".", quiet = TRUE)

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
output_dir <- "results/seven_datasets"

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
resume <- TRUE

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

repair_gse207029 <- function(seu) {
  seu@graphs <- list()
  seu@neighbors <- list()
  rna_cells <- colnames(seu[["RNA"]])
  if (nrow(seu@meta.data) != length(rna_cells)) {
    stop("GSE207029 metadata and RNA assay contain different cell counts.", call. = FALSE)
  }
  rownames(seu@meta.data) <- rna_cells
  SeuratObject::DefaultAssay(seu) <- "RNA"
  seu
}

run_one_study <- function(study, path) {
  checkpoint <- file.path(output_dir, "datasets", paste0(study, "_scfactorial.rds"))
  if (resume && file.exists(checkpoint)) {
    existing <- tryCatch(read_scfactorial(checkpoint), error = function(error) NULL)
    if (inherits(existing, "AnalysisResult")) {
      message("[", study, "] Loading current-schema checkpoint.")
      return(existing)
    }
    message("[", study, "] Ignoring legacy or invalid checkpoint.")
  }

  message("[", study, "] Reading Seurat object.")
  seu <- readRDS(path)
  if (identical(study, "GSE207029")) seu <- repair_gse207029(seu)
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
    max_size = gsea_max_size
  )
  save_scfactorial(result, checkpoint, compress = FALSE)
  message("[", study, "] Saved checkpoint with status ", result$status, ".")
  result
}

# Single-study analyses --------------------------------------------------------

dataset_results <- Map(run_one_study, names(dataset_paths), dataset_paths)
names(dataset_results) <- names(dataset_paths)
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
    max_size = gsea_max_size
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

dataset_failures <- sum(!usable)
message(
  "Completed seven-study analysis: ", length(meta$celltype_results),
  " successful and ", nrow(meta$failures), " failed Meta cell type(s); ",
  dataset_failures, " study dataset(s) lacked usable interaction results. Results: ",
  normalizePath(output_dir, mustWork = FALSE)
)
