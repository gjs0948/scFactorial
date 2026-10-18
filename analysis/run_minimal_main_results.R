#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE)
args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default) { z <- grep(paste0("^--", name, "="), args, value = TRUE); if (!length(z)) default else sub(paste0("^--", name, "="), "", z[[1L]]) }
project_root <- normalizePath(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L]))), ".."))
source(file.path(project_root, "analysis", "harmonized_factorial_v2.R"))
results_root <- get_arg("results", file.path(project_root, "..", "2_scFactorial_project_files", "results"))
ncores <- as.integer(get_arg("cores", "4")); if (!is.finite(ncores) || ncores < 1) ncores <- 1L
gene_root <- file.path(results_root, "gene_interaction_v2")
program_root <- file.path(results_root, "fixed_program_interaction_v2")
gsea_root <- file.path(results_root, "directional_gsea_v2")
out_root <- file.path(results_root, "minimal_main_results")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
for (x in c("gene_meta", "program_meta", "gsea", "diagnostics", "manifests")) dir.create(file.path(out_root, x), recursive = TRUE, showWarnings = FALSE)

read_many <- function(files) {
  if (!length(files)) return(data.frame())
  if (requireNamespace("data.table", quietly = TRUE)) return(dplyr::bind_rows(lapply(files, data.table::fread, data.table = FALSE, showProgress = FALSE)))
  dplyr::bind_rows(lapply(files, v2_read_tsv))
}
fit_one <- function(d, keys, effect_column) {
  if (length(unique(d$study_id)) < 3L) return(NULL)
  fit <- tryCatch(metafor::rma.uni(yi = d[[effect_column]], sei = d$standard_error, method = "REML", test = "knha"), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  pred <- stats::predict(fit)
  row <- d[1L, keys, drop = FALSE]
  cbind(row, data.frame(effect = as.numeric(fit$b), standard_error = fit$se,
    ci_lower = fit$ci.lb, ci_upper = fit$ci.ub, prediction_lower = pred$pi.lb,
    prediction_upper = pred$pi.ub, p_value = fit$pval, tau2 = fit$tau2,
    i2 = fit$I2, q = fit$QE, q_p_value = fit$QEp, n_studies = fit$k,
    direction_consistency = max(mean(d[[effect_column]] > 0), mean(d[[effect_column]] < 0)),
    evidence_scope = if (fit$k >= 5) "main_evidence_candidate" else "exploratory_3_to_4_studies"))
}
meta_fast <- function(d, keys, effect_column, cores) {
  if (!nrow(d)) return(data.frame())
  grp <- interaction(d[keys], drop = TRUE, lex.order = TRUE)
  pieces <- split(d, grp)
  result <- parallel::mclapply(pieces, fit_one, keys = keys, effect_column = effect_column, mc.cores = cores, mc.preschedule = FALSE)
  out <- dplyr::bind_rows(result)
  if (nrow(out)) out$fdr <- stats::p.adjust(out$p_value, method = "BH")
  out
}

edge_files <- list.files(file.path(gene_root, "per_study"), pattern = "_t50_edger.tsv$", recursive = TRUE, full.names = TRUE)
gene <- read_many(edge_files)
gene <- gene[gene$analysis_level == "target_subtype" & gene$threshold == 50 & gene$model_status == "PASS" & gene$tissue == "Tumor", , drop = FALSE]
message("Loaded main gene rows: ", nrow(gene))
v2_write_tsv(gene, file.path(out_root, "gene_meta", "edgeR_target_subtype_t50_PASS_tumor_study_results.tsv"))

program_files <- list.files(file.path(program_root, "per_study"), pattern = "_t50_gsva_effects.tsv$", recursive = TRUE, full.names = TRUE)
program <- read_many(program_files)
program <- program[program$analysis_level == "target_subtype" & program$threshold == 50 &
  program$model_status == "PASS" & program$study_id != "GSE264426", , drop = FALSE]
message("Loaded main program rows: ", nrow(program))
program_keys <- c("analysis_level", "cell_type", "program_id", "scoring_method")
program_meta <- meta_fast(program, program_keys, "effect", ncores)
if (nrow(program_meta)) {
  fdr_group <- interaction(program_meta$analysis_level, program_meta$cell_type,
    program_meta$scoring_method, drop = TRUE)
  program_meta$fdr <- ave(program_meta$p_value, fdr_group, FUN = stats::p.adjust, method = "BH")
}
v2_write_tsv(program, file.path(out_root, "program_meta", "GSVA_target_subtype_t50_PASS_study_results.tsv"))
v2_write_tsv(program_meta, file.path(out_root, "program_meta", "GSVA_target_subtype_t50_PASS_meta.tsv"))

gsea_files <- list.files(file.path(gsea_root, "per_study"), pattern = "_t50_edger_(hallmark_mouse|immport_mouse)\\.tsv$", recursive = TRUE, full.names = TRUE)
gsea <- read_many(gsea_files)
gsea <- gsea[gsea$analysis_level == "target_subtype" & gsea$threshold == 50 &
  gsea$model_status == "PASS" & gsea$study_id != "GSE264426", , drop = FALSE]
if (nrow(gsea)) {
  summary <- v2_pathway_summary(gsea)
  v2_write_tsv(gsea, file.path(out_root, "gsea", "edgeR_target_subtype_t50_PASS_study_level_gsea.tsv"))
  v2_write_tsv(summary$summary, file.path(out_root, "gsea", "pathway_direction_summary.tsv"))
  v2_write_tsv(summary$overlaps, file.path(out_root, "gsea", "leading_edge_overlap.tsv"))
}
manifest <- data.frame(scope = "minimal_main_results", analysis_level = "target_subtype", threshold = 50,
  gene_method = "edgeR", program_method = "GSVA", tissue = "Tumor", n_gene_rows = nrow(gene),
  n_gene_meta = NA_integer_, n_program_rows = nrow(program), n_program_meta = nrow(program_meta),
  n_gsea_rows = nrow(gsea), cores = ncores, created_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE))
v2_write_tsv(manifest, file.path(out_root, "manifests", "minimal_main_results_manifest.tsv"))
report <- c("# scTIMEcomb 最小主分析执行报告", "",
  paste0("完成时间（UTC）：", format(Sys.time(), tz = "UTC", usetz = TRUE)), "",
  "## 已完成", "",
  "- 主分析限定为 target_subtype、每样本至少 50 个细胞、PASS、肿瘤组织。",
  "- 基因层面保留 edgeR study-level interaction 结果；单基因随机效应 Meta 按原计划定位为补充分析，未纳入本最小主结果。",
  "- 固定 438 个 mouse 程序使用 GSVA；以 REML + Knapp–Hartung 进行 program-level Meta。",
  "- directional GSEA 使用 edgeR signed sqrt(QLF)，NES 仅作跨研究描述性方向比较，包含 leading-edge overlap。", "",
  "## 明确未运行（非主结果）", "",
  "- major、20/100 阈值、DESeq2、ssGSEA、leave-one-study-out、单基因随机效应 Meta。",
  "- TdLN（GSE264426）不纳入肿瘤组织 Meta；其 study-level checkpoint 保留在原 v2 目录。", "",
  paste0("- 程序 Meta strata：", nrow(program_meta), "；主证据候选（至少 5 个研究）：", sum(program_meta$n_studies >= 5L)),
  paste0("- direction GSEA pathway strata：", if (exists("summary")) nrow(summary$summary) else 0L))
writeLines(report, file.path(out_root, "scTIMEcomb_minimal_main_results_report_zh.md"), useBytes = TRUE)
message("Minimal main results complete: gene Meta intentionally deferred as supplementary; program strata=", nrow(program_meta), ", cores=", ncores)
