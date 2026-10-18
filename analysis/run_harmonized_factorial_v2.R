#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE)
args <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) return(default)
  sub(paste0("^--", name, "="), "", hit[[1L]])
}
script_dir <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])))
project_root <- normalizePath(file.path(script_dir, ".."))
source(file.path(project_root, "analysis", "harmonized_factorial_v2.R"))
if (!requireNamespace("scFactorial", quietly = TRUE)) stop("Install scFactorial before running v2.")
if (!requireNamespace("readxl", quietly = TRUE)) stop("readxl is required.")

design_path <- arg("design", file.path(project_root, "..", "2_scFactorial_project_files", "study_design.tsv"))
sidecar_root <- arg("sidecars", file.path(project_root, "results", "harmonized_annotation_v1", "per_study_metadata"))
results_root <- arg("output", file.path(project_root, "results"))
stage <- arg("stage", "all")
force <- tolower(arg("force", "false")) %in% c("true", "1", "yes")
requested <- arg("studies", paste(V2_STUDY_ORDER, collapse = ","))
studies <- trimws(strsplit(requested, ",", fixed = TRUE)[[1L]])
unknown <- setdiff(studies, V2_STUDY_ORDER); if (length(unknown)) stop("Unknown studies: ", paste(unknown, collapse = ", "))

design <- v2_read_tsv(design_path)
if (!all(studies %in% unique(design$study_id))) stop("Design is missing requested studies.")
root <- file.path(results_root, "harmonized_pseudobulk_v2")
program_root <- file.path(results_root, "fixed_program_interaction_v2")
gene_root <- file.path(results_root, "gene_interaction_v2")
gsea_root <- file.path(results_root, "directional_gsea_v2")
for (x in c(root, program_root, gene_root, gsea_root)) dir.create(x, recursive = TRUE, showWarnings = FALSE)
for (x in c("per_study", "combined_tables", "sensitivity", "meta", "diagnostics", "plots", "logs", "manifests")) {
  for (y in c(root, program_root, gene_root, gsea_root)) dir.create(file.path(y, x), recursive = TRUE, showWarnings = FALSE)
}

workbook <- file.path(project_root, "..", "2_scFactorial_project_files", "汇总免疫状态基因集_final.xlsx")
registry <- v2_build_program_registry(workbook, program_root)
hallmark <- arg("hallmark", "/home/gaojs/0_from_s1/5_Refdata/gene_set/Msigdbr/mh.all.v2024.1.Mm.symbols.gmt")
immport <- arg("immport", "/home/gaojs/0_from_s1/5_Refdata/gene_set/ImmPort/mouse_filter_gene_list_list.rds")
pathways <- v2_pathways(hallmark, immport, gsea_root)

if (stage %in% c("all", "pseudobulk")) for (study in studies) {
  message("[pseudobulk] ", study)
  v2_prepare_study(study, design, sidecar_root, root, force = force)
}
if (stage %in% c("all", "models", "programs", "gsea")) for (study in studies) {
  message("[models/programs/gsea] ", study)
  v2_run_study_analysis(study, root, program_root, gene_root, gsea_root, registry, pathways, force = force)
}

if (stage %in% c("all", "meta")) {
  edge_path <- file.path(gene_root, "combined_tables", "edgeR_gene_interactions.tsv")
  deseq_path <- file.path(gene_root, "combined_tables", "DESeq2_gene_interactions.tsv")
  concordance_path <- file.path(gene_root, "combined_tables", "gene_interaction_method_concordance.tsv")
  compact_ready <- file.exists(edge_path) && file.exists(deseq_path) && file.exists(concordance_path)
  edge <- if (compact_ready) data.frame(done = TRUE) else v2_bind_files(list.files(file.path(gene_root, "per_study"), pattern = "_edger.tsv$", recursive = TRUE, full.names = TRUE))
  deseq <- if (compact_ready) data.frame(done = TRUE) else v2_bind_files(list.files(file.path(gene_root, "per_study"), pattern = "_deseq2.tsv$", recursive = TRUE, full.names = TRUE))
  if (nrow(edge)) {
    if (!file.exists(edge_path)) v2_write_tsv(edge, edge_path)
    if (!file.exists(deseq_path)) v2_write_tsv(deseq, deseq_path)
    if (!file.exists(concordance_path)) v2_write_tsv(v2_concordance(edge, deseq), concordance_path)
    meta_edge <- v2_bind_files(list.files(file.path(gene_root, "per_study"), pattern = "_t50_edger.tsv$", recursive = TRUE, full.names = TRUE))
    meta_deseq <- v2_bind_files(list.files(file.path(gene_root, "per_study"), pattern = "_t50_deseq2.tsv$", recursive = TRUE, full.names = TRUE))
    for (method in c("edgeR", "DESeq2")) {
      d <- if (method == "edgeR") meta_edge else meta_deseq
      d <- d[d$model_status == "PASS" & d$sequenced_fraction != "Tumor-draining lymph node (TdLN)", , drop = FALSE]
      if (!nrow(d)) next
      d$effect <- d$log2_fold_change; d$study_id <- as.character(d$study_id)
      meta <- v2_meta_table(d, c("analysis_level", "cell_type", "gene"), "effect", "standard_error")
      v2_write_tsv(meta$summary, file.path(gene_root, "meta", paste0(tolower(method), "_gene_meta.tsv")))
      v2_write_tsv(meta$leave_one_out, file.path(gene_root, "meta", paste0(tolower(method), "_gene_meta_leave_one_out.tsv")))
    }
  }
  gsea_files <- list.files(file.path(gsea_root, "per_study"), pattern = "\\.tsv$", recursive = TRUE, full.names = TRUE)
  gsea <- v2_bind_files(gsea_files)
  if (nrow(gsea)) {
    v2_write_tsv(gsea, file.path(gsea_root, "combined_tables", "study_level_directional_gsea.tsv"))
    summary <- v2_pathway_summary(gsea)
    v2_write_tsv(summary$summary, file.path(gsea_root, "combined_tables", "pathway_direction_summary.tsv"))
    v2_write_tsv(summary$overlaps, file.path(gsea_root, "combined_tables", "leading_edge_overlap.tsv"))
  }
  program_files <- list.files(file.path(program_root, "per_study"), pattern = "_effects.tsv$", recursive = TRUE, full.names = TRUE)
  programs <- v2_bind_files(program_files)
  if (nrow(programs)) {
    v2_write_tsv(programs, file.path(program_root, "combined_tables", "program_interactions.tsv"))
    programs$effect <- programs$effect; programs$study_id <- as.character(programs$study_id)
    programs <- programs[programs$threshold == 50L & programs$model_status == "PASS" & programs$analysis_level == "target_subtype", , drop = FALSE]
    if (nrow(programs)) for (method in unique(programs$scoring_method)) {
      d <- programs[programs$scoring_method == method, , drop = FALSE]
      meta <- v2_meta_table(d, c("analysis_level", "cell_type", "program_id", "scoring_method"), "effect", "standard_error")
      v2_write_tsv(meta$summary, file.path(program_root, "meta", paste0(tolower(method), "_program_meta.tsv")))
    }
  }
  audits <- v2_bind_files(list.files(file.path(root, "per_study"), pattern = "threshold_audit.tsv$",
    recursive = TRUE, full.names = TRUE))
  report <- file.path(results_root, "scTIMEcomb_v2_execution_report_zh.md")
  dir.create(dirname(report), recursive = TRUE, showWarnings = FALSE)
  status_counts <- if (nrow(audits)) as.data.frame(table(audits$status)) else data.frame()
  lines <- c("# scTIMEcomb v2 执行报告", "", paste0("生成时间（UTC）：", format(Sys.time(), tz = "UTC", usetz = TRUE)),
    "", "## 已完成", "", paste0("- 研究顺序：", paste(studies, collapse = "、")),
    "- annotation：harmonized v1 sidecar，逐 barcode exact join；未覆盖原始 RDS。",
    "- pseudobulk：target_subtype 主分析与 major 敏感性分析分离；阈值 20/50/100 均审计。",
    "- 基因交互：edgeR quasi-likelihood 为主，DESeq2 为敏感性；批次状态为 not_adjusted_confirmed_not_confounded。",
    "- 程序：438 个 mouse 固定程序均冻结为 primary；GSVA 与 ssGSEA 分开。",
    "- GSEA：edgeR 使用 signed sqrt(QLF)（仅 1-df），DESeq2 使用 Wald statistic；NES 跨研究比较仅描述性。", "",
    "## 状态审计", "")
  if (nrow(status_counts)) lines <- c(lines, paste0("- ", status_counts$Var1, "：", status_counts$Freq, " 个 stratum"))
  lines <- c(lines, "", "## 证据边界", "", "- threshold 50 且 PASS 才进入主 Meta；EXPLORATORY 保留但不进入主 Meta。", "- STOP 不输出正式 P 值、FDR、SE 或 CI。", "- TdLN 与肿瘤组织不混入同一 Meta。", "- 本流程未生成 cNMF、response archetype、药物预测或外部验证结果。", "")
  writeLines(lines, report, useBytes = TRUE)
}
message("Completed harmonized factorial v2 stage=", stage)
