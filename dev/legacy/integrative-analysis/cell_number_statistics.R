library(Seurat)
library(dplyr)
library(tibble)

summarize_celltype <- function(
    seu,
    dataset,
    celltype_col,
    sample_col = "sample",
    min_cells = 50
){
  
  meta <- seu@meta.data
  
  ## 只保留需要的两列
  meta <- data.frame(
    celltype = as.character(meta[[celltype_col]]),
    sample   = as.character(meta[[sample_col]]),
    stringsAsFactors = FALSE
  )
  
  ## 去掉NA
  meta <- meta[!is.na(meta$celltype), ]
  
  ## 每个 sample 的细胞数
  tb <- as.data.frame(table(meta$celltype, meta$sample))
  
  colnames(tb) <- c("celltype","sample","n_cells")
  
  tb <- tb[tb$n_cells > 0, ]
  
  res <- tb |>
    dplyr::group_by(celltype) |>
    dplyr::summarise(
      dataset = dataset,
      total_cells = sum(n_cells),
      n_samples = dplyr::n(),
      min_cells_in_sample = min(n_cells),
      max_cells_in_sample = max(n_cells),
      median_cells = median(n_cells),
      mean_cells = round(mean(n_cells),1),
      all_samples_pass = all(n_cells >= min_cells),
      passed_samples = sum(n_cells >= min_cells),
      .groups = "drop"
    )
  
  res
}

dataset_paths <- c(
  "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset_backup/GSE167192/rds/aggr_seurat.rds",
  "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset_backup/GSE180296/rds/aggr_seurat.rds",
  "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset_backup/GSE207029/rds/aggr_seurat.rds",
  "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset/GSE217160/rds/aggr_seurat.rds",
  "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset/GSE264426/rds/aggr_seurat.rds",
  "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset_backup/GSE295974/rds/aggr_seurat.rds",
  "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset_backup/GSE300712/rds/aggr_seurat.rds"
)

major_list <- list()
subtype_list <- list()

for(path in dataset_paths){
  
  dataset <- basename(dirname(dirname(path)))
  
  cat("Processing:", dataset, "\n")
  
  seu <- readRDS(path)
  
  major_list[[dataset]] <-
    summarize_celltype(
      seu,
      dataset = dataset,
      celltype_col = "ImmGenData_labels_major"
    )
  
  subtype_list[[dataset]] <-
    summarize_celltype(
      seu,
      dataset = dataset,
      celltype_col = "ImmGenData_labels_subtypes"
    )
  
  rm(seu)
  
  gc(verbose = FALSE)
}

major_table <- bind_rows(major_list)

subtype_table <- bind_rows(subtype_list)

summary_table <- bind_rows(major_table, subtype_table)