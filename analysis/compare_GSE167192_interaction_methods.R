#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(scFactorial)
  library(Seurat)
})

input <- "/home/gaojs/0_from_s1/1_Project/1_scRNA-seq_db/dataset_backup/GSE167192/rds/aggr_seurat.rds"
out_dir <- "/home/gaojs/0_from_s1/1_Project/2_scFactorial/results/GSE167192_DESeq2_vs_edgeR"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

seu <- readRDS(input)
seu$treatment <- dplyr::case_when(
  grepl("^control", seu$sample) ~ "Control",
  grepl("^ICB", seu$sample) ~ "ICB",
  grepl("^drug", seu$sample) ~ "Partner",
  grepl("^comb", seu$sample) ~ "Combination",
  TRUE ~ NA_character_
)
seu$ICB <- seu$treatment %in% c("ICB", "Combination")
seu$Partner <- seu$treatment %in% c("Partner", "Combination")
seu$condition <- seu$treatment

design <- check_design(
  seu, sample_col = "sample", condition_col = "condition",
  celltype_col = "ImmGenData_labels_major",
  condition_map = c(Control = "Control", ICB = "ConditionA", Partner = "ConditionB", Combination = "Combination"),
  min_samples_per_condition = 1L,
  verbose = FALSE
)
if (design$status == "FAIL") stop("GSE167192 design failed: ", paste(design$messages, collapse = "; "))

pseudobulk <- make_pseudobulk(
  seu, design, assay = "RNA", min_cells_per_sample = 50L,
  min_total_cells = 150L, aggregation_method = "sum", verbose = FALSE
)
if (pseudobulk$status == "FAIL") stop("GSE167192 pseudobulk failed.")

deseq2 <- fit_interaction(pseudobulk, method = "DESeq2", verbose = FALSE)
edger <- fit_interaction(pseudobulk, method = "edgeR", verbose = FALSE)
saveRDS(list(study = "GSE167192", DESeq2 = deseq2, edgeR = edger),
        file.path(out_dir, "GSE167192_interaction_DESeq2_vs_edgeR.rds"))

rows <- list()
for (ct in union(deseq2$successful_celltypes, edger$successful_celltypes)) {
  for (effect in c("main_a", "main_b", "interaction")) {
    d <- if (ct %in% names(deseq2$celltype_results)) deseq2$celltype_results[[ct]]$effects[[effect]] else NULL
    e <- if (ct %in% names(edger$celltype_results)) edger$celltype_results[[ct]]$effects[[effect]] else NULL
    rows[[length(rows) + 1L]] <- data.frame(
      celltype = ct, effect = effect,
      DESeq2_genes = if (is.null(d)) 0L else nrow(d),
      edgeR_genes = if (is.null(e)) 0L else nrow(e),
      DESeq2_significant = if (is.null(d)) 0L else sum(d$fdr < 0.05, na.rm = TRUE),
      edgeR_significant = if (is.null(e)) 0L else sum(e$fdr < 0.05, na.rm = TRUE),
      stringsAsFactors = FALSE)
  }
}
comparison <- do.call(rbind, rows)
write.csv(comparison, file.path(out_dir, "GSE167192_interaction_DESeq2_vs_edgeR_summary.csv"), row.names = FALSE)
message("Saved GSE167192 DESeq2/edgeR comparison results to ", out_dir)
