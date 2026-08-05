library(tidyverse)
library(ggplot2)
library(fgsea)
library(Seurat)
library(patchwork)
library(DESeq2)

# 加载数据
GSE207029_seurat <- read_rds(file = "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset_backup/GSE207029/rds/aggr_seurat.rds")

# 创建治疗组因子
GSE207029_seurat$treatment <- case_when(
  str_detect(GSE207029_seurat$sample, "^control") ~ "Control",
  str_detect(GSE207029_seurat$sample, "^ICB")     ~ "ICB",
  str_detect(GSE207029_seurat$sample, "^drug")    ~ "Partner",
  str_detect(GSE207029_seurat$sample, "^comb")    ~ "Combination"
)

# 创建 ICB 和 Partner 二元因子
GSE207029_seurat$ICB      <- ifelse(GSE207029_seurat$treatment %in% c("ICB", "Combination"), 1, 0)
GSE207029_seurat$Partner  <- ifelse(GSE207029_seurat$treatment %in% c("Partner", "Combination"), 1, 0)

table(GSE207029_seurat$treatment)  # 检查分布

make_pseudobulk_strict <- function(seu_obj, 
                                   celltype_col = "ImmGenData_labels_major", 
                                   sample_col = "sample",
                                   min_cells_per_sample = 50) {
  
  Idents(seu_obj) <- celltype_col
  pseudobulk_list <- list()
  qc_summary <- list()
  
  celltypes <- unique(seu_obj[[celltype_col]][,1])
  
  for (ct in celltypes) {
    cells_use <- rownames(
      seu_obj@meta.data[
        seu_obj@meta.data[[celltype_col]] == ct,
        ,
        drop = FALSE
      ]
    )
    
    if(length(cells_use) == 0)
      next
    
    sub <- subset(
      seu_obj,
      cells = cells_use
    )
    total_cells <- ncol(sub)
    
    # 按样本统计每个样本的细胞数
    cell_per_sample <- table(sub[[sample_col]][,1])
    
    # 检查是否所有样本都满足最小细胞数要求
    samples_with_data <- names(cell_per_sample)
    all_samples_sufficient <- all(cell_per_sample >= min_cells_per_sample)
    
    # 记录QC信息
    qc_summary[[ct]] <- tibble(
      celltype = ct,
      total_cells = total_cells,
      n_samples = length(cell_per_sample),
      min_cells_in_sample = min(cell_per_sample),
      max_cells_in_sample = max(cell_per_sample),
      all_samples_pass = all_samples_sufficient,
      passed_samples = sum(cell_per_sample >= min_cells_per_sample)
    )
    
    # 严格过滤：只有所有样本都 >= min_cells_per_sample 才保留
    if (!all_samples_sufficient || total_cells < 200) {  # 额外总细胞数保护
      next
    }
    
    # 生成pseudobulk（原始count）
    counts <- AggregateExpression(sub, 
                                  assays = "RNA", 
                                  return.seurat = FALSE,
                                  group.by = sample_col)$RNA
    
    pseudobulk_list[[ct]] <- counts
    cat("✓ Retained:", ct, "| total cells:", total_cells, "| min per sample:", min(cell_per_sample), "\n")
  }
  
  qc_df <- bind_rows(qc_summary)
  print(qc_df %>% arrange(desc(all_samples_pass)))
  
  cat("\n最终保留的细胞类型数量:", length(pseudobulk_list), "\n")
  
  return(list(pseudobulk = pseudobulk_list, qc = qc_df))
}

# ====================== 使用 ======================
GSE207029_seurat@graphs <- list()
GSE207029_seurat@neighbors <- list()
rownames(GSE207029_seurat@meta.data) <- colnames(GSE207029_seurat@assays$RNA@counts)
  
result <- make_pseudobulk_strict(GSE207029_seurat, 
                                 min_cells_per_sample = 50)   # 可改为30或100

pb_list <- result$pseudobulk     # 用于后续DESeq2
qc_table <- result$qc            # 保存查看

run_interaction_deseq2 <- function(counts_mat,
                                   min_count = 10,
                                   alpha = 0.05){
  
  sample_names <- colnames(counts_mat)
  
  coldata <- data.frame(
    sample = sample_names,
    group = stringr::str_extract(sample_names,"^[^_]+"),
    ICB = stringr::str_detect(sample_names,"^ICB|^comb"),
    Partner = stringr::str_detect(sample_names,"^drug|^comb"),
    stringsAsFactors = FALSE
  )
  
  rownames(coldata) <- coldata$sample
  
  coldata$ICB <- factor(coldata$ICB,levels=c(FALSE,TRUE))
  coldata$Partner <- factor(coldata$Partner,levels=c(FALSE,TRUE))
  
  dds <- DESeqDataSetFromMatrix(
    countData = round(counts_mat),
    colData = coldata,
    design = ~ ICB * Partner
  )
  
  dds <- dds[rowSums(counts(dds)) >= min_count,]
  
  dds <- DESeq(dds,quiet=TRUE)
  
  vst_obj <- vst(dds,blind=FALSE)
  
  res_icb <- results(
    dds,
    name="ICB_TRUE_vs_FALSE",
    alpha=alpha
  )
  
  res_partner <- results(
    dds,
    name="Partner_TRUE_vs_FALSE",
    alpha=alpha
  )
  
  res_interaction <- results(
    dds,
    name="ICBTRUE.PartnerTRUE",
    alpha=alpha
  )
  
  res_icb_df <- as.data.frame(res_icb) |>
    rownames_to_column("gene")
  
  res_partner_df <- as.data.frame(res_partner) |>
    rownames_to_column("gene")
  
  res_interaction_df <- as.data.frame(res_interaction) |>
    rownames_to_column("gene")
  
  list(
    dds = dds,
    vst = vst_obj,
    coldata = coldata,
    res_icb = res_icb_df,
    res_partner = res_partner_df,
    res_interaction = res_interaction_df
  )
  
}

interaction_results <- list()

for(celltype in names(pb_list)){
  
  cat("Running:",celltype,"\n")
  
  interaction_results[[celltype]] <-
    tryCatch(
      run_interaction_deseq2(pb_list[[celltype]]),
      error=function(e){
        message(celltype," failed")
        NULL
      }
    )
  
}

write_rds(x = interaction_results, file = "~/0_from_s1/1_Project/2_scFactorial/test/GSE207029_interaction_results.rds")
