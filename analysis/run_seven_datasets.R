#!/usr/bin/env Rscript

# Seven-dataset scFactorial analysis driver.
# Run this script from the scFactorial project root.

options(stringsAsFactors = FALSE)

required_packages <- c(
  "Seurat", "SeuratObject", "DESeq2", "dplyr", "fgsea", "metafor",
  "msigdbr"
)
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop(
    "Missing required package(s): ", paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

module_files <- c(
  "R/utils-validation.R",
  "R/metadata.R",
  "R/pseudobulk.R",
  "R/deseq2-interaction.R",
  "R/gsea.R",
  "R/conservation.R",
  "R/meta.R"
)
invisible(lapply(module_files, sys.source, envir = globalenv()))

# -----------------------------------------------------------------------------
# Configuration
# -----------------------------------------------------------------------------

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
treatment_col <- "sample"
assay <- "RNA"

min_cells_per_sample <- 50
min_total_cells <- 200
min_count <- 10
deseq_alpha <- 0.05
min_datasets <- 3
gsea_min_size <- 10
gsea_max_size <- 500

# TRUE reuses completed per-dataset and per-cell-type RDS files.
resume <- TRUE

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "datasets"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(output_dir, "celltypes"), recursive = TRUE, showWarnings = FALSE)

dataset_names <- names(dataset_paths)
dataset_paths <- stats::setNames(
  path.expand(unname(dataset_paths)),
  dataset_names
)
immport_path <- path.expand(immport_path)
if (length(dataset_paths) != 7L ||
    is.null(names(dataset_paths)) ||
    any(!nzchar(names(dataset_paths)))) {
  stop("`dataset_paths` must contain exactly seven uniquely named datasets.", call. = FALSE)
}
if (anyDuplicated(names(dataset_paths))) {
  stop("Dataset names in `dataset_paths` must be unique.", call. = FALSE)
}
missing_inputs <- c(dataset_paths[!file.exists(dataset_paths)])
if (!file.exists(immport_path)) {
  missing_inputs <- c(missing_inputs, ImmPort = immport_path)
}
if (length(missing_inputs) > 0L) {
  stop(
    "Input file(s) not found:\n",
    paste(names(missing_inputs), missing_inputs, sep = ": ", collapse = "\n"),
    call. = FALSE
  )
}

# -----------------------------------------------------------------------------
# Gene sets
# -----------------------------------------------------------------------------

message("Loading Hallmark and ImmPort gene sets.")
hallmark_table <- msigdbr::msigdbr(
  db_species = "MM",
  species = "Mus musculus",
  collection = "MH"
)
hallmark_pathways <- split(hallmark_table$gene_symbol, hallmark_table$gs_name)
immport_pathways <- readRDS(immport_path)

# -----------------------------------------------------------------------------
# Per-dataset pseudobulk and DESeq2 interaction analysis
# -----------------------------------------------------------------------------

repair_gse207029 <- function(seu) {
  # Preserve the object repair used by the original GSE207029 analysis script.
  seu@graphs <- list()
  seu@neighbors <- list()
  rna_cells <- colnames(seu[["RNA"]])
  if (nrow(seu@meta.data) != length(rna_cells)) {
    stop("GSE207029 metadata rows do not match cells; row names cannot be repaired.")
  }
  rownames(seu@meta.data) <- rna_cells
  if (!identical(rownames(seu@meta.data), colnames(seu[["RNA"]]))) {
    stop("GSE207029 metadata row-name repair failed.")
  }
  seu
}

run_one_dataset <- function(dataset, seurat_path) {
  output_file <- file.path(
    output_dir,
    "datasets",
    paste0(dataset, "_scfactorial.rds")
  )
  if (resume && file.exists(output_file)) {
    message("[", dataset, "] Loading checkpoint: ", output_file)
    return(readRDS(output_file))
  }

  message("[", dataset, "] Reading Seurat object.")
  seu <- readRDS(seurat_path)
  if (identical(dataset, "GSE207029")) {
    seu <- repair_gse207029(seu)
  }

  metadata <- prepare_factorial_metadata(
    seu = seu,
    sample_col = sample_col,
    celltype_col = celltype_col,
    treatment_col = treatment_col
  )
  pseudobulk <- make_pseudobulk(
    seu = seu,
    metadata = metadata,
    assay = assay,
    min_cells_per_sample = min_cells_per_sample,
    min_total_cells = min_total_cells
  )

  rm(seu)
  invisible(gc(verbose = FALSE))

  interaction <- run_celltype_interactions(
    pseudobulk = pseudobulk$pseudobulk,
    sample_metadata = pseudobulk$sample_metadata,
    min_count = min_count,
    alpha = deseq_alpha,
    quiet = TRUE
  )
  result <- list(
    dataset = dataset,
    parameters = list(
      sample_col = sample_col,
      celltype_col = celltype_col,
      treatment_col = treatment_col,
      assay = assay,
      min_cells_per_sample = min_cells_per_sample,
      min_total_cells = min_total_cells,
      min_count = min_count,
      alpha = deseq_alpha
    ),
    sample_metadata = pseudobulk$sample_metadata,
    pseudobulk_qc = pseudobulk$qc,
    pseudobulk = pseudobulk$pseudobulk,
    interaction_results = interaction$results,
    failures = interaction$failures
  )
  saveRDS(result, output_file, compress = FALSE)
  message(
    "[", dataset, "] Saved ", length(interaction$results),
    " successful cell-type result(s): ", output_file
  )
  result
}

dataset_results <- Map(run_one_dataset, names(dataset_paths), dataset_paths)
names(dataset_results) <- names(dataset_paths)
if (length(dataset_results) == 0L) {
  stop("No datasets were executed; check the names in `dataset_paths`.", call. = FALSE)
}
saveRDS(
  lapply(dataset_results, `[[`, "pseudobulk_qc"),
  file.path(output_dir, "all_pseudobulk_qc.rds")
)

# Keep only the result shape expected by extract_celltype_results().
interaction_results <- lapply(dataset_results, `[[`, "interaction_results")
celltype_presence <- lapply(interaction_results, names)
all_celltypes <- sort(unique(unlist(celltype_presence, use.names = FALSE)))
celltype_dataset_count <- vapply(
  all_celltypes,
  function(celltype) sum(vapply(
    celltype_presence,
    function(available) celltype %in% available,
    logical(1)
  )),
  integer(1)
)
eligible_celltypes <- all_celltypes[celltype_dataset_count >= min_datasets]

availability <- data.frame(
  celltype = all_celltypes,
  n_datasets = unname(celltype_dataset_count),
  eligible = unname(celltype_dataset_count) >= min_datasets,
  stringsAsFactors = FALSE
)
saveRDS(availability, file.path(output_dir, "celltype_availability.rds"))
utils::write.csv(
  availability,
  file.path(output_dir, "celltype_availability.csv"),
  row.names = FALSE
)

# -----------------------------------------------------------------------------
# Cross-dataset v2 conservation, v3 random-effects Meta, and pooled-effect GSEA
# -----------------------------------------------------------------------------

run_one_celltype <- function(celltype) {
  safe_name <- gsub("[^A-Za-z0-9_.-]+", "_", celltype)
  output_file <- file.path(
    output_dir,
    "celltypes",
    paste0(safe_name, "_cross_dataset.rds")
  )
  if (resume && file.exists(output_file)) {
    message("[", celltype, "] Loading cross-dataset checkpoint.")
    return(readRDS(output_file))
  }

  message("[", celltype, "] Running cross-dataset analyses.")
  celltype_results <- extract_celltype_results(interaction_results, celltype)

  conservation <- run_conservation_analysis(
    celltype_results = celltype_results,
    hallmark_pathways = hallmark_pathways,
    immport_pathways = immport_pathways,
    padj_cutoff = 0.05,
    min_datasets = min_datasets,
    min_size = gsea_min_size,
    max_size = gsea_max_size
  )

  meta_table <- build_meta_table(celltype_results)
  meta <- run_random_effects_meta(
    meta_table = meta_table,
    min_studies = min_datasets,
    p_adjust_method = "BH"
  )
  meta_gsea <- run_meta_gsea(
    meta_result = meta,
    hallmark_pathways = hallmark_pathways,
    immport_pathways = immport_pathways,
    rank_by = "pooled_beta",
    min_size = gsea_min_size,
    max_size = gsea_max_size
  )

  result <- list(
    celltype = celltype,
    datasets = names(celltype_results),
    conservation = conservation,
    meta = meta,
    meta_gsea = meta_gsea
  )
  saveRDS(result, output_file, compress = FALSE)

  utils::write.csv(
    meta$summary,
    file.path(output_dir, "celltypes", paste0(safe_name, "_meta_summary.csv")),
    row.names = FALSE
  )
  utils::write.csv(
    conservation$conserved_gene,
    file.path(output_dir, "celltypes", paste0(safe_name, "_conserved_genes.csv")),
    row.names = FALSE
  )
  result
}

cross_dataset_attempts <- lapply(
  eligible_celltypes,
  function(celltype) {
    tryCatch(
      run_one_celltype(celltype),
      error = function(error) structure(
        list(celltype = celltype, error = conditionMessage(error)),
        class = "scfactorial_batch_error"
      )
    )
  }
)
names(cross_dataset_attempts) <- eligible_celltypes
failed <- vapply(
  cross_dataset_attempts,
  inherits,
  logical(1),
  what = "scfactorial_batch_error"
)
cross_dataset_results <- cross_dataset_attempts[!failed]
cross_dataset_failures <- if (any(failed)) {
  dplyr::bind_rows(lapply(
    cross_dataset_attempts[failed],
    function(error) data.frame(
      celltype = error$celltype,
      stage = "cross_dataset",
      error = error$error,
      stringsAsFactors = FALSE
    )
  ))
} else {
  data.frame(celltype = character(), stage = character(), error = character())
}
utils::write.csv(
  cross_dataset_failures,
  file.path(output_dir, "cross_dataset_failures.csv"),
  row.names = FALSE
)

saveRDS(
  list(
    dataset_files = dataset_paths,
    celltype_availability = availability,
    eligible_celltypes = eligible_celltypes,
    cross_dataset_results = cross_dataset_results,
    cross_dataset_failures = cross_dataset_failures
  ),
  file.path(output_dir, "seven_dataset_summary.rds"),
  compress = FALSE
)

message(
  "Completed seven-dataset analysis: ", length(cross_dataset_results),
  " successful and ", nrow(cross_dataset_failures),
  " failed cell type(s). Results: ", normalizePath(output_dir)
)
