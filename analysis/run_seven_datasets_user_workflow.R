#!/usr/bin/env Rscript

# A minimal example for seven interaction analyses, meta-analysis,
# and GSE217160 drug repurposing.

library(scFactorial)
library(Seurat)
library(Asgard)

dataset_paths <- c(
  GSE167192 = "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset_backup/GSE167192/rds/aggr_seurat.rds",
  GSE180296 = "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset_backup/GSE180296/rds/aggr_seurat.rds",
  GSE207029 = "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset_backup/GSE207029/rds/aggr_seurat.rds",
  GSE217160 = "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset/GSE217160/rds/aggr_seurat.rds",
  GSE264426 = "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset/GSE264426/rds/aggr_seurat.rds",
  GSE295974 = "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset_backup/GSE295974/rds/aggr_seurat.rds",
  GSE300712 = "~/0_from_s1/1_Project/1_scRNA-seq_db/dataset_backup/GSE300712/rds/aggr_seurat.rds"
)

output_dir <- "results/seven_datasets_example"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Run the interaction analysis for each dataset.
analyses <- list()

for (study in names(dataset_paths)) {
  message("Running ", study)
  seu <- readRDS(path.expand(dataset_paths[[study]]))

  sample_name <- as.character(seu$sample)
  seu$condition <- NA_character_
  seu$condition[grepl("^(control|ctrl)", sample_name, ignore.case = TRUE)] <- "Control"
  seu$condition[grepl("^ICB", sample_name, ignore.case = TRUE)] <- "ConditionA"
  seu$condition[grepl("^(drug|partner)", sample_name, ignore.case = TRUE)] <- "ConditionB"
  seu$condition[grepl("^(comb|combo|combination)", sample_name, ignore.case = TRUE)] <- "Combination"

  analyses[[study]] <- run_scfactorial(
    seu,
    sample_col = "sample",
    condition_col = "condition",
    celltype_col = "ImmGenData_labels_major",
    assay = "RNA",
    min_cells_per_sample = 50,
    min_total_cells = 200,
    min_count = 10,
    alpha = 0.05,
    gene_sets = NULL
  )

  save_scfactorial(
    analyses[[study]],
    file.path(output_dir, paste0(study, "_analysis.rds")),
    compress = FALSE
  )
}

# Inspect one study's interaction-effect tables.
gse217160_interaction <- get_effects(
  analyses$GSE217160,
  effect = "interaction"
)
print(names(gse217160_interaction))
print(head(gse217160_interaction[[1]]))

# 2. Run the cross-study random-effects meta-analysis.
interaction_results <- lapply(analyses, function(x) x$interaction)

meta <- meta_interaction(
  interaction_results,
  method = "REML",
  min_studies = 3,
  p_adjust_method = "BH"
)

save_scfactorial(
  meta,
  file.path(output_dir, "meta_analysis.rds"),
  compress = FALSE
)

print(meta)
print(meta$celltype_availability)

# Run GSEA using the meta-analysis consensus effects.
gene_sets <- readRDS(
  "~/0_from_s1/5_Refdata/gene_set/ImmPort/mouse_filter_gene_list_list.rds"
)

meta_gsea <- run_enrichment(
  meta,
  gene_sets = gene_sets,
  min_size = 10,
  max_size = 500
)

save_scfactorial(
  meta_gsea,
  file.path(output_dir, "meta_gsea.rds"),
  compress = FALSE
)

print(head(as.data.frame(meta_gsea), 10))

# 3. Run ASGARD drug repurposing for GSE217160.
gene_map_table <- read.delim(
  "/home/gaojs/0_from_s1/5_Refdata/ensemble/human2mouse.txt",
  check.names = FALSE
)

gene_map_table <- gene_map_table[
  !is.na(gene_map_table[["Mouse gene name"]]) &
    nzchar(gene_map_table[["Mouse gene name"]]) &
    !is.na(gene_map_table[["Gene name"]]) &
    nzchar(gene_map_table[["Gene name"]]),
]

gene_map_table <- gene_map_table[
  !duplicated(gene_map_table[["Mouse gene name"]]),
]

gene_map <- setNames(
  gene_map_table[["Gene name"]],
  gene_map_table[["Mouse gene name"]]
)

gctx_paths <- list(
  gse92742 = "/home/gaojs/3_Download/Asgard/GSE92742_Broad_LINCS_Level5_COMPZ.MODZ_n473647x12328.gctx",
  gse70138 = "/home/gaojs/3_Download/Asgard/GSE70138_Broad_LINCS_Level5_COMPZ_n118050x12328_2017-03-06.gctx"
)

drug <- run_drug_reposition(
  interaction = analyses$GSE217160$interaction,
  design = analyses$GSE217160$design,
  tissue = "skin",
  cases = paste0("comb_", 1:4),
  reference_profiles = "/home/gaojs/5_Refdata/Asgard/cmap.ref.profiles",
  gctx_paths = gctx_paths,
  gene_map = gene_map,
  connectivity = "positive",
  drug_type = "FDA",
  effect = "interaction",
  keep_raw = TRUE
)

# Compare native ASGARD DrugScore with positive interaction simulation.
signatures <- build_drug_signatures(
  analyses$GSE217160$interaction,
  effect = "interaction",
  gene_map = gene_map
)

cell_metadata <- analyses$GSE217160$design$cell_metadata
cell_metadata$cluster <- cell_metadata$celltype

positive_simulation <- score_positive_simulation(
  cell_metadata = cell_metadata,
  cluster_degs = signatures,
  cluster_drugs = drug$raw_results$identified,
  tissue = "skin",
  cases = paste0("comb_", 1:4),
  gctx_paths = gctx_paths
)

analyses$GSE217160 <- add_analysis_stage(
  analyses$GSE217160,
  drug
)

save_scfactorial(
  analyses$GSE217160,
  file.path(output_dir, "GSE217160_analysis_with_drug.rds"),
  compress = FALSE
)

write.csv(
  get_drugs(drug, level = "aggregate"),
  file.path(output_dir, "GSE217160_drug_ranking.csv"),
  row.names = FALSE
)

saveRDS(
  positive_simulation,
  file.path(output_dir, "GSE217160_positive_simulation.rds")
)

write.csv(
  positive_simulation$aggregate_results,
  file.path(output_dir, "GSE217160_positive_simulation_ranking.csv"),
  row.names = FALSE
)

asgard_scores <- get_drugs(drug, level = "aggregate")
positive_scores <- positive_simulation$aggregate_results
asgard_scores$drug_key <- make.names(asgard_scores$drug)
positive_scores$drug_key <- make.names(positive_scores$drug)

score_comparison <- merge(
  asgard_scores,
  positive_scores,
  by = "drug_key",
  suffixes = c("_asgard", "_positive")
)
score_comparison$asgard_rank <- rank(-score_comparison$therapeutic_score)
score_comparison$positive_rank <- rank(-score_comparison$positive_simulation_score)
score_comparison$rank_difference <-
  score_comparison$asgard_rank - score_comparison$positive_rank
score_comparison <- score_comparison[order(score_comparison$positive_rank), ]

write.csv(
  score_comparison,
  file.path(output_dir, "GSE217160_drug_score_comparison.csv"),
  row.names = FALSE
)

print(head(get_drugs(drug, level = "aggregate"), 10))
print(head(positive_simulation$aggregate_results, 10))
