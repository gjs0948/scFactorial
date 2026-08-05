library(tidyverse)
library(ggplot2)
library(fgsea)
library(Seurat)
library(patchwork)
library(DESeq2)

# 加载数据
GSE217160_seurat <- read_rds(file = "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset/GSE217160/rds/aggr_seurat.rds")

# 创建治疗组因子
GSE217160_seurat$treatment <- case_when(
  str_detect(GSE217160_seurat$sample, "^control") ~ "Control",
  str_detect(GSE217160_seurat$sample, "^ICB")     ~ "ICB",
  str_detect(GSE217160_seurat$sample, "^drug")    ~ "Partner",
  str_detect(GSE217160_seurat$sample, "^comb")    ~ "Combination"
)

# 创建 ICB 和 Partner 二元因子
GSE217160_seurat$ICB      <- ifelse(GSE217160_seurat$treatment %in% c("ICB", "Combination"), 1, 0)
GSE217160_seurat$Partner  <- ifelse(GSE217160_seurat$treatment %in% c("Partner", "Combination"), 1, 0)

table(GSE217160_seurat$treatment)  # 检查分布

make_pseudobulk_strict <- function(seu_obj, 
                                   celltype_col = "ImmGenData_labels_major", 
                                   sample_col = "sample",
                                   min_cells_per_sample = 50) {
  
  Idents(seu_obj) <- celltype_col
  pseudobulk_list <- list()
  qc_summary <- list()
  
  celltypes <- unique(seu_obj[[celltype_col]][,1])
  
  for (ct in celltypes) {
    sub <- subset(seu_obj, idents = ct)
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
result <- make_pseudobulk_strict(GSE217160_seurat, 
                                 min_cells_per_sample = 50)   # 可改为30或100

pb_list <- result$pseudobulk     # 用于后续DESeq2
qc_table <- result$qc            # 保存查看

counts_mat <- result$pseudobulk$Macrophages

sample_names <- colnames(counts_mat)

coldata <- data.frame(
  sample = sample_names,
  group = str_extract(sample_names, "^[^-]+"),  # comb, control, drug, ICB
  ICB = str_detect(sample_names, "^ICB|^comb"),
  Partner = str_detect(sample_names, "^drug|^comb"),
  stringsAsFactors = TRUE
)

# 确保因子水平（Control为参考）
coldata$ICB     <- factor(coldata$ICB, levels = c(FALSE, TRUE))
coldata$Partner <- factor(coldata$Partner, levels = c(FALSE, TRUE))

print(table(coldata$group))

dds <- DESeqDataSetFromMatrix(
  countData = round(counts_mat),   # 确保整数
  colData = coldata,
  design = ~ ICB * Partner         # 核心：交互模型
)

# 预过滤低表达基因（推荐）
dds <- dds[rowSums(counts(dds)) >= 10, ]

dds <- DESeq(dds, test = "Wald", quiet = FALSE)

res_interaction <- results(dds, 
                           name = "ICBTRUE.PartnerTRUE",   # 交互项
                           alpha = 0.05)

res_icb <- results(dds,
                   name = "ICB_TRUE_vs_FALSE",
                   alpha = 0.05)

res_partner <- results(dds,
                   name = "Partner_TRUE_vs_FALSE",
                   alpha = 0.05)

res_interaction_df <- as.data.frame(res_interaction) %>%
  rownames_to_column("gene") %>%
  arrange(padj) %>%
  mutate(
    significant = padj < 0.05 & abs(log2FoldChange) > 1,
    direction = case_when(
      log2FoldChange > 1 & padj < 0.05 ~ "Up",
      log2FoldChange < -1 & padj < 0.05 ~ "Down",
      TRUE ~ "NS"
    )
  )

res_icb_df <- as.data.frame(res_icb) %>%
  rownames_to_column("gene") %>%
  arrange(padj) %>%
  mutate(
    significant = padj < 0.05 & abs(log2FoldChange) > 1,
    direction = case_when(
      log2FoldChange > 1 & padj < 0.05 ~ "Up",
      log2FoldChange < -1 & padj < 0.05 ~ "Down",
      TRUE ~ "NS"
    )
  )

res_partner_df <- as.data.frame(res_partner) %>%
  rownames_to_column("gene") %>%
  arrange(padj) %>%
  mutate(
    significant = padj < 0.05 & abs(log2FoldChange) > 1,
    direction = case_when(
      log2FoldChange > 1 & padj < 0.05 ~ "Up",
      log2FoldChange < -1 & padj < 0.05 ~ "Down",
      TRUE ~ "NS"
    )
  )

volcano <- ggplot(res_df, aes(log2FoldChange, -log10(padj), color = direction)) +
  geom_point(alpha = 0.8, size = 1.2) +
  scale_color_manual(values = c("Up" = "red", "Down" = "blue", "NS" = "grey70")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(title = "Macrophages: ICB × Partner Interaction",
       x = "log2 Fold Change (Interaction)",
       y = "-log10 adjusted p-value") +
  theme_minimal()

gene <- "Prxl2c"

expr <- FetchData(
  GSE217160_seurat,
  vars=c(gene,"treatment","sample")
)

expr_summary <- expr %>%
  group_by(sample,treatment) %>%
  summarise(expr=mean(.data[[gene]]),.groups="drop")

ggplot(expr_summary,
       aes(x=treatment,
           y=expr,
           group=1))+
  geom_point(size=3)+
  geom_line(linewidth=1)+
  theme_bw()

vsd <- vst(dds, blind = FALSE)
expr <- assay(vsd)["Ccl8", ]

plot_df <- cbind(coldata, expr = expr)

ggplot(plot_df,
       aes(x = Partner,
           y = expr,
           group = ICB,
           color = ICB)) +
  geom_point(size = 3) +
  stat_summary(fun = mean, geom = "line", linewidth = 1) +
  theme_classic() +
  labs(y = "VST expression")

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

write_rds(x = interaction_results, file = "~/0_from_s1/1_Project/2_scFactorial/test/GSE217160_interaction_results.rds")