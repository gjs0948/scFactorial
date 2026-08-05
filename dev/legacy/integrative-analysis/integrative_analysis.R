library(tidyverse)
library(ggplot2)
library(fgsea)
library(msigdbr)

GSE217160_interaction_results <- read_rds(file = "~/0_from_s1/1_Project/2_scFactorial/test/GSE217160_interaction_results.rds")
GSE264426_interaction_results <- read_rds(file = "~/0_from_s1/1_Project/2_scFactorial/test/GSE264426_interaction_results.rds")
GSE167192_interaction_results <- read_rds(file = "~/0_from_s1/1_Project/2_scFactorial/test/GSE167192_interaction_results.rds")
GSE180296_interaction_results <- read_rds(file = "~/0_from_s1/1_Project/2_scFactorial/test/GSE180296_interaction_results.rds")
GSE207029_interaction_results <- read_rds(file = "~/0_from_s1/1_Project/2_scFactorial/test/GSE207029_interaction_results.rds")
GSE295974_interaction_results <- read_rds(file = "~/0_from_s1/1_Project/2_scFactorial/test/GSE295974_interaction_results.rds")
GSE300712_interaction_results <- read_rds(file = "~/0_from_s1/1_Project/2_scFactorial/test/GSE300712_interaction_results.rds")

library(ComplexUpset)

## 每个数据集可分析的细胞类型
celltype_list <- list(
  GSE167192 = names(GSE167192_interaction_results),
  GSE180296 = names(GSE180296_interaction_results),
  GSE207029 = names(GSE207029_interaction_results),
  GSE217160 = names(GSE217160_interaction_results),
  GSE264426 = names(GSE264426_interaction_results),
  GSE295974 = names(GSE295974_interaction_results),
  GSE300712 = names(GSE300712_interaction_results)
)

## 所有细胞类型
all_celltypes <- sort(unique(unlist(celltype_list)))

## 构建Dataset × CellType矩阵
upset_df <- data.frame(CellType = all_celltypes)

for(ds in names(celltype_list)){
  upset_df[[ds]] <- all_celltypes %in% celltype_list[[ds]]
}

upset(
  upset_df,
  intersect = names(celltype_list),
  name = "Dataset",
  width_ratio = 0.25,
  min_size = 1,
  sort_sets = FALSE,
  set_sizes = (
    upset_set_size() +
      ggplot2::labs(x = "Cell type")
  )
)

library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(grid)

## 每个数据集可分析细胞类型
celltype_list <- list(
  GSE167192 = names(GSE167192_interaction_results),
  GSE180296 = names(GSE180296_interaction_results),
  GSE207029 = names(GSE207029_interaction_results),
  GSE217160 = names(GSE217160_interaction_results),
  GSE264426 = names(GSE264426_interaction_results),
  GSE295974 = names(GSE295974_interaction_results),
  GSE300712 = names(GSE300712_interaction_results)
)

## 构建Presence/Absence矩阵
all_celltypes <- sort(unique(unlist(celltype_list)))

mat <- sapply(
  celltype_list,
  function(x) as.numeric(all_celltypes %in% x)
)

rownames(mat) <- all_celltypes

## 根据出现次数排序（推荐）
mat <- mat[
  order(rowSums(mat), decreasing = TRUE),
]

## 绘图
Heatmap(
  mat,
  name = "Available",
  
  col = c(
    "0" = "#F7F7F7",   # 浅灰
    "1" = "#9ECAE1"    # Nature风格浅蓝
  ),
  
  rect_gp = gpar(col = "white", lwd = 1),
  
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 11),
  
  column_names_rot = 45,
  column_names_gp = gpar(fontsize = 11),
  
  heatmap_legend_param = list(
    at = c(0,1),
    labels = c("Absent","Present"),
    title = "Pseudo-bulk"
  )
)

hallmark <- msigdbr( db_species = "MM", species="Mus musculus", collection ="MH" )
hallmark_list <- split(hallmark$gene_symbol, hallmark$gs_name) 
mouse_immport_gene_list <- read_rds(file = "~/0_from_s1/5_Refdata/gene_set/ImmPort/mouse_filter_gene_list_list.rds")

interaction_list <- list(
  GSE167192 = GSE167192_interaction_results,
  GSE180296 = GSE180296_interaction_results,
  GSE207029 = GSE207029_interaction_results,
  GSE217160 = GSE217160_interaction_results,
  GSE264426 = GSE264426_interaction_results,
  GSE295974 = GSE295974_interaction_results,
  GSE300712 = GSE300712_interaction_results
)

extract_celltype_result <- function(
    interaction_list,
    celltype){
  
  res <- list()
  
  for(ds in names(interaction_list)){
    
    if(celltype %in% names(interaction_list[[ds]])){
      
      res[[ds]] <- interaction_list[[ds]][[celltype]]
      
    }
    
  }
  
  res
  
}

make_geneList <- function(res_df,
                          score = "log2FoldChange"){
  
  geneList <- res_df[[score]]
  names(geneList) <- res_df$gene
  
  geneList <- geneList[!is.na(geneList)]
  geneList <- geneList[!duplicated(names(geneList))]
  
  sort(geneList, decreasing = TRUE)
  
}

pairwise_gene_compare <- function(
    res1,
    res2,
    dataset1,
    dataset2,
    padj_cutoff = 0.05){
  
  df1 <- res1$res_interaction %>%
    dplyr::filter(!is.na(log2FoldChange)) %>%
    dplyr::select(gene, log2FoldChange, padj)
  
  df2 <- res2$res_interaction %>%
    dplyr::filter(!is.na(log2FoldChange)) %>%
    dplyr::select(gene, log2FoldChange, padj)
  
  compare_df <-
    inner_join(
      df1 %>%
        dplyr::rename(
          logFC_1 = log2FoldChange,
          padj_1 = padj
        ),
      df2 %>%
        dplyr::rename(
          logFC_2 = log2FoldChange,
          padj_2 = padj
        ),
      by="gene"
    )
  
  cor_res <-
    cor.test(
      compare_df$logFC_1,
      compare_df$logFC_2,
      method="spearman"
    )
  
  shared_sig <-
    compare_df %>%
    dplyr::filter(
      padj_1<padj_cutoff,
      padj_2<padj_cutoff
    ) %>%
    mutate(
      pattern=
        case_when(
          logFC_1>0 &
            logFC_2>0
          ~"Positive",
          logFC_1<0 &
            logFC_2<0
          ~"Negative",
          TRUE
          ~"Discordant"
        )
    )
  
  p <-
    ggplot(
      compare_df,
      aes(logFC_1,logFC_2)
    )+
    geom_point(alpha=.6)+
    geom_smooth(method="lm",se=FALSE)+
    theme_bw()+
    labs(
      x=dataset1,
      y=dataset2,
      title=paste(dataset1,"vs",dataset2)
    )
  
  list(
    compare_df=compare_df,
    cor=cor_res,
    shared_sig=shared_sig,
    plot=p
  )
}

pairwise_fgsea <- function(
    res1,
    res2,
    pathways){
  
  geneList1 <- make_geneList(res1$res_interaction)
  geneList2 <- make_geneList(res2$res_interaction)
  
  fgsea1 <-
    fgsea(
      pathways=pathways,
      stats=geneList1,
      minSize=10,
      maxSize=500
    )
  
  fgsea2 <-
    fgsea(
      pathways=pathways,
      stats=geneList2,
      minSize=10,
      maxSize=500
    )
  
  compare <-
    inner_join(
      fgsea1 %>%
        select(pathway,NES,padj),
      fgsea2 %>%
        select(pathway,NES,padj),
      by="pathway",
      suffix=c("_1","_2")
    )
  
  cor_res <-
    cor.test(
      compare$NES_1,
      compare$NES_2,
      method="spearman"
    )
  
  list(
    fgsea1=fgsea1,
    fgsea2=fgsea2,
    compare=compare,
    cor=cor_res
  )
}

run_cross_dataset_analysis <- function(
    celltype_result,
    hallmark_list,
    immport_list){
  
  ds <- names(celltype_result)
  pair <- combn(ds,2,simplify=FALSE)
  gene_results <- list()
  hallmark_results <- list()
  immport_results <- list()
  
  for(i in seq_along(pair)){
    d1 <- pair[[i]][1]
    d2 <- pair[[i]][2]
    pair_name <- paste(d1,d2,sep="_vs_")
    gene_results[[pair_name]] <-
      pairwise_gene_compare(
        celltype_result[[d1]],
        celltype_result[[d2]],
        d1,
        d2
      )
    
    hallmark_results[[pair_name]] <-
      pairwise_fgsea(
        celltype_result[[d1]],
        celltype_result[[d2]],
        hallmark_list
      )
    
    immport_results[[pair_name]] <-
      pairwise_fgsea(
        celltype_result[[d1]],
        celltype_result[[d2]],
        immport_list
      )
    
  }
  
  list(
    gene=gene_results,
    hallmark=hallmark_results,
    immport=immport_results
  )
}

macrophage_result <- extract_celltype_result(
  interaction_list,
  "Macrophages"
)

tcell_result <- extract_celltype_result(
  interaction_list,
  "T cells"
)

nkt_result <- extract_celltype_result(
  interaction_list,
  "NKT"
)

macrophage_analysis <- run_cross_dataset_analysis(
  macrophage_result,
  hallmark_list,
  mouse_immport_gene_list
)

tcell_analysis <- run_cross_dataset_analysis(
  extract_celltype_result(interaction_list, "T cells"),
  hallmark_list,
  mouse_immport_gene_list
)

nkt_analysis <- run_cross_dataset_analysis(
  extract_celltype_result(interaction_list, "NKT"),
  hallmark_list,
  mouse_immport_gene_list
)

build_gene_matrix <- function(celltype_result,
                              value = "log2FoldChange",
                              result = "res_interaction"){
  
  gene_matrix <- lapply(names(celltype_result), function(ds){
    
    celltype_result[[ds]][[result]] %>%
      dplyr::select(gene, all_of(value)) %>%
      dplyr::rename(!!ds := all_of(value))
    
  }) %>%
    purrr::reduce(full_join, by = "gene")
  
  gene_matrix
  
}

build_padj_matrix <- function(celltype_result,
                              result = "res_interaction"){
  
  padj_matrix <- lapply(names(celltype_result), function(ds){
    
    celltype_result[[ds]][[result]] %>%
      dplyr::select(gene, padj) %>%
      dplyr::rename(!!ds := padj)
    
  }) %>%
    purrr::reduce(full_join, by = "gene")
  
  padj_matrix
  
}

build_fgsea_matrix <- function(celltype_result,
                               pathways,
                               result = "res_interaction"){
  
  fgsea_list <- lapply(names(celltype_result), function(ds){
    
    geneList <- make_geneList(celltype_result[[ds]][[result]])
    
    fgsea(
      pathways = pathways,
      stats = geneList,
      minSize = 10,
      maxSize = 500
    ) %>%
      dplyr::select(pathway, NES, padj) %>%
      dplyr::rename(
        !!paste0(ds,"_NES") := NES,
        !!paste0(ds,"_padj") := padj
      )
    
  })
  
  fgsea_matrix <- purrr::reduce(fgsea_list, full_join, by = "pathway")
  
  fgsea_matrix
  
}

find_conserved_gene <- function(logFC_matrix,
                                padj_matrix,
                                min_dataset = 3,
                                padj_cutoff = 0.05){
  
  genes <- logFC_matrix$gene
  
  logfc <- as.matrix(logFC_matrix[,-1])
  padj <- as.matrix(padj_matrix[,-1])
  
  positive <- apply(logfc > 0 & padj < padj_cutoff,1,sum,na.rm=TRUE)
  negative <- apply(logfc < 0 & padj < padj_cutoff,1,sum,na.rm=TRUE)
  
  res <- tibble(
    gene = genes,
    positive = positive,
    negative = negative,
    occurrence = pmax(positive,negative),
    direction = ifelse(positive>=negative,"Up","Down")
  ) %>%
    dplyr::filter(occurrence >= min_dataset) %>%
    arrange(desc(occurrence))
  
  res
  
}

find_conserved_gene_v2 <- function(logFC_matrix,
                                   padj_matrix,
                                   padj_cutoff = 0.05,
                                   min_dataset = 3) {
  
  genes <- logFC_matrix$gene
  
  # 转换为纯数值矩阵，剥离gene列
  logfc <- as.matrix(logFC_matrix[, -1])
  padj <- as.matrix(padj_matrix[, -1])
  
  N_total <- ncol(logfc) # 总数据集个数
  
  # 1. 数据集覆盖率 (在多少个数据集中 logFC 不为 NA)
  n_obs <- rowSums(!is.na(logfc))
  
  # 预过滤：仅保留在至少 min_dataset 个数据集中检测到的基因
  keep_idx <- n_obs >= min_dataset
  genes <- genes[keep_idx]
  logfc <- logfc[keep_idx, , drop = FALSE]
  padj <- padj[keep_idx, , drop = FALSE]
  n_obs <- n_obs[keep_idx]
  
  # 2. 效应量大小 (平均与中位数 logFC)
  mean_logFC <- rowMeans(logfc, na.rm = TRUE)
  median_logFC <- apply(logfc, 1, median, na.rm = TRUE)
  
  # 3. 方向一致性 (正向和负向的数据集个数)
  n_pos <- rowSums(logfc > 0, na.rm = TRUE)
  n_neg <- rowSums(logfc < 0, na.rm = TRUE)
  
  # 一致性得分：取主导方向的比例 (0.5 到 1.0)
  consistency <- pmax(n_pos, n_neg) / n_obs
  direction <- ifelse(n_pos >= n_neg, "Up", "Down")
  
  # 4. 显著性频率 (padj < 0.05 的数据集个数)
  n_sig <- rowSums(padj < padj_cutoff, na.rm = TRUE)
  
  # 5. 计算 Conservation Score
  # 结合方向符号，正数代表保守上调，负数代表保守下调
  conservation_score <- mean_logFC * (consistency^2) * sqrt(n_obs / N_total) * (1 + n_sig)
  
  # 整合结果为 DataFrame
  res <- tibble(
    gene = genes,
    direction = direction,
    n_obs = n_obs,
    n_pos = n_pos,
    n_neg = n_neg,
    n_sig = n_sig,
    consistency_rate = round(consistency, 3),
    mean_logFC = round(mean_logFC, 4),
    median_logFC = round(median_logFC, 4),
    conservation_score = round(conservation_score, 4),
    abs_score = abs(conservation_score)
  ) %>%
    # 根据得分的绝对值进行降序排序，把跨数据集最保守、效应最强的基因排在最前
    arrange(desc(abs_score))
  
  return(res)
}

find_conserved_pathway <- function(fgsea_matrix,
                                   padj_cutoff = 0.05,
                                   min_dataset = 3){
  
  nes <- fgsea_matrix %>%
    dplyr::select(ends_with("_NES"))
  
  padj <- fgsea_matrix %>%
    dplyr::select(ends_with("_padj"))
  
  positive <- apply((as.matrix(nes)>0)&(as.matrix(padj)<padj_cutoff),1,sum,na.rm=TRUE)
  negative <- apply((as.matrix(nes)<0)&(as.matrix(padj)<padj_cutoff),1,sum,na.rm=TRUE)
  
  tibble(
    pathway = fgsea_matrix$pathway,
    positive = positive,
    negative = negative,
    occurrence = pmax(positive,negative),
    direction = ifelse(positive>=negative,"Activated","Suppressed")
  ) %>%
    dplyr::filter(occurrence >= min_dataset) %>%
    arrange(desc(occurrence))
  
}

run_meta_analysis <- function(celltype_result,
                              hallmark_list,
                              immport_list){
  
  logFC_matrix <- build_gene_matrix(celltype_result)
  
  padj_matrix <- build_padj_matrix(celltype_result)
  
  hallmark_matrix <- build_fgsea_matrix(
    celltype_result,
    hallmark_list
  )
  
  immport_matrix <- build_fgsea_matrix(
    celltype_result,
    immport_list
  )
  
  conserved_gene <- find_conserved_gene_v2(
    logFC_matrix,
    padj_matrix,
    padj_cutoff = 0.05,
    min_dataset = 3 
  )
  
  conserved_hallmark <- find_conserved_pathway(
    hallmark_matrix
  )
  
  conserved_immport <- find_conserved_pathway(
    immport_matrix
  )
  
  list(
    logFC_matrix = logFC_matrix,
    padj_matrix = padj_matrix,
    hallmark_matrix = hallmark_matrix,
    immport_matrix = immport_matrix,
    conserved_gene = conserved_gene,
    conserved_hallmark = conserved_hallmark,
    conserved_immport = conserved_immport
  )
  
}

macrophage_meta <- run_meta_analysis(
  macrophage_result,
  hallmark_list,
  mouse_immport_gene_list
)

tcell_meta <- run_meta_analysis(
  extract_celltype_result(interaction_list,"T cells"),
  hallmark_list,
  mouse_immport_gene_list
)

nkt_meta <- run_meta_analysis(
  extract_celltype_result(interaction_list,"NKT"),
  hallmark_list,
  mouse_immport_gene_list
)

find_conserved_pathway_v2 <- function(fgsea_matrix,
                                      padj_cutoff = 0.05,
                                      min_dataset = 3) {
  
  pathways <- fgsea_matrix$pathway
  
  # 提取 NES 和 padj 矩阵
  nes_mat <- fgsea_matrix %>% 
    dplyr::select(ends_with("_NES")) %>% 
    as.matrix()
  
  padj_mat <- fgsea_matrix %>% 
    dplyr::select(ends_with("_padj")) %>% 
    as.matrix()
  
  N_total <- ncol(nes_mat)
  
  # 1. 覆盖率 (在多少个数据集中成功计算了该通路的 NES)
  n_obs <- rowSums(!is.na(nes_mat))
  
  # 预过滤：仅保留在至少 min_dataset 个数据集中出现的通路
  keep_idx <- n_obs >= min_dataset
  pathways <- pathways[keep_idx]
  nes_mat <- nes_mat[keep_idx, , drop = FALSE]
  padj_mat <- padj_mat[keep_idx, , drop = FALSE]
  n_obs <- n_obs[keep_idx]
  
  # 2. 效应量大小 (平均 NES 与中位数 NES)
  mean_NES <- rowMeans(nes_mat, na.rm = TRUE)
  median_NES <- apply(nes_mat, 1, median, na.rm = TRUE)
  
  # 3. 方向一致性 (正向和负向的数据集个数)
  n_pos <- rowSums(nes_mat > 0, na.rm = TRUE)
  n_neg <- rowSums(nes_mat < 0, na.rm = TRUE)
  
  # 一致性得分：取主导方向的比例
  consistency <- pmax(n_pos, n_neg) / n_obs
  direction <- ifelse(n_pos >= n_neg, "Activated", "Suppressed")
  
  # 4. 显著性频率 (padj < 0.05 的数据集个数)
  n_sig <- rowSums(padj_mat < padj_cutoff, na.rm = TRUE)
  
  # 5. 计算 Conservation Score
  conservation_score <- mean_NES * (consistency^2) * sqrt(n_obs / N_total) * (1 + n_sig)
  
  # 整合结果为 DataFrame
  res <- tibble(
    pathway = pathways,
    direction = direction,
    n_obs = n_obs,
    n_pos = n_pos,
    n_neg = n_neg,
    n_sig = n_sig,
    consistency_rate = round(consistency, 3),
    mean_NES = round(mean_NES, 4),
    median_NES = round(median_NES, 4),
    conservation_score = round(conservation_score, 4),
    abs_score = abs(conservation_score)
  ) %>%
    arrange(desc(abs_score))
  
  return(res)
}

run_meta_analysis_v2 <- function(celltype_result,
                                 hallmark_list,
                                 immport_list){
  
  logFC_matrix <- build_gene_matrix(celltype_result)
  padj_matrix <- build_padj_matrix(celltype_result)
  hallmark_matrix <- build_fgsea_matrix(celltype_result, hallmark_list)
  immport_matrix <- build_fgsea_matrix(celltype_result, immport_list)
  
  # 使用新的基因打分函数
  conserved_gene <- find_conserved_gene_v2(
    logFC_matrix, padj_matrix, padj_cutoff = 0.05, min_dataset = 3
  )
  
  # 使用新的通路打分函数 (Hallmark)
  conserved_hallmark <- find_conserved_pathway_v2(
    hallmark_matrix, padj_cutoff = 0.05, min_dataset = 3
  )
  
  # 使用新的通路打分函数 (ImmPort)
  conserved_immport <- find_conserved_pathway_v2(
    immport_matrix, padj_cutoff = 0.05, min_dataset = 3
  )
  
  list(
    logFC_matrix = logFC_matrix,
    padj_matrix = padj_matrix,
    hallmark_matrix = hallmark_matrix,
    immport_matrix = immport_matrix,
    conserved_gene = conserved_gene,
    conserved_hallmark = conserved_hallmark,
    conserved_immport = conserved_immport
  )
}

macrophage_meta_v2 <- run_meta_analysis_v2(
  macrophage_result,
  hallmark_list,
  mouse_immport_gene_list
)

tcell_meta_v2 <- run_meta_analysis_v2(
  extract_celltype_result(interaction_list,"T cells"),
  hallmark_list,
  mouse_immport_gene_list
)

nkt_meta_v2 <- run_meta_analysis_v2(
  extract_celltype_result(interaction_list,"NKT"),
  hallmark_list,
  mouse_immport_gene_list
)

#随机效应元分析
library(metafor)

build_meta_table <- function(celltype_result,
                             result = "res_interaction"){
  
  purrr::imap_dfr(
    celltype_result,
    function(x, dataset){
      
      x[[result]] %>%
        dplyr::select(
          gene,
          beta = log2FoldChange,
          se = lfcSE
        ) %>%
        mutate(dataset = dataset)
      
    }
  )
  
}

direction_consistency <- function(beta){
  
  sign_vec <- sign(beta)
  
  sign_vec <- sign_vec[sign_vec != 0]
  
  if(length(sign_vec)==0) return(NA)
  
  max(mean(sign_vec>0),
      mean(sign_vec<0))
  
}

meta_one_gene <- function(df){
  
  fit <- metafor::rma(
    yi = beta,
    sei = se,
    data = df,
    method = "REML"
  )
  
  leave1 <- leave1out(fit)
  
  summary <- tibble(
    
    pooled_beta = as.numeric(fit$b),
    
    pooled_se = fit$se,
    
    ci.lb = fit$ci.lb,
    
    ci.ub = fit$ci.ub,
    
    zval = fit$zval,
    
    pvalue = fit$pval,
    
    tau2 = fit$tau2,
    
    I2 = fit$I2,
    
    H2 = fit$H2,
    
    QE = fit$QE,
    
    QEp = fit$QEp,
    
    k = fit$k,
    
    consistency = direction_consistency(df$beta)
    
  )
  
  list(
    
    summary = summary,
    
    model = fit,
    
    leave1out = leave1,
    
    forest_data = df
    
  )
  
}

run_meta_analysis_v3 <- function(meta_table,
                              min_study = 3){
  
  gene_list <- split(meta_table, meta_table$gene)
  
  result <- purrr::imap(
    
    gene_list,
    
    function(df,gene){
      
      df <- df %>%
        dplyr::filter(
          !is.na(beta),
          !is.na(se),
          se>0
        )
      
      if(nrow(df)<min_study)
        return(NULL)
      
      fit <- tryCatch(
        
        meta_one_gene(df),
        
        error=function(e) NULL
        
      )
      
      if(is.null(fit))
        return(NULL)
      
      fit$summary$gene <- gene
      
      fit
      
    }
    
  )
  
  result <- result[!purrr::map_lgl(result,is.null)]
  
  summary_table <-
    
    purrr::map_dfr(result,"summary")
  
  list(
    
    summary = summary_table,
    
    detail = result
    
  )
  
}

macrophage_meta_input <- build_meta_table(macrophage_result)

macrophage_meta_v3 <- run_meta_analysis_v3(macrophage_meta_input)

tcell_meta_input <- build_meta_table(tcell_result)

tcell_meta_v3 <- run_meta_analysis_v3(tcell_meta_input)

nkt_meta_input <- build_meta_table(nkt_result)

nkt_meta_v3 <- run_meta_analysis_v3(nkt_meta_input)
