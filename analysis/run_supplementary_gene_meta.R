#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(metafor)
})

args <- commandArgs(trailingOnly = TRUE)
opts <- list(
  input = "results/minimal_main_results/gene_meta/edgeR_target_subtype_t50_PASS_tumor_study_results.tsv",
  output = "results/minimal_main_results/gene_meta_supplementary",
  cores = 4L, `chunk-size` = 500L, `min-studies` = 3L
)
for (a in args) {
  if (!grepl("^--[^=]+=", a)) stop("Arguments must use --name=value: ", a)
  z <- strsplit(sub("^--", "", a), "=", fixed = TRUE)[[1L]]
  nm <- z[1L]; val <- paste(z[-1L], collapse = "=")
  if (!nm %in% names(opts)) stop("Unknown option: --", nm)
  opts[[nm]] <- val
}
opts$cores <- as.integer(opts$cores)
opts$`chunk-size` <- as.integer(opts$`chunk-size`)
opts$`min-studies` <- as.integer(opts$`min-studies`)
if (anyNA(unlist(opts[c("cores", "chunk-size", "min-studies")]))) stop("Numeric options are invalid")
if (opts$cores < 1L || opts$`chunk-size` < 1L || opts$`min-studies` < 3L) stop("Invalid numeric option")

started <- Sys.time()
input <- normalizePath(opts$input, mustWork = TRUE)
out <- normalizePath(opts$output, mustWork = FALSE)
dirs <- file.path(out, c("per_cell_type", "combined", "diagnostics", "manifests"))
invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))

atomic_fwrite <- function(x, path) {
  tmp <- tempfile(pattern = paste0(".", basename(path), "."), tmpdir = dirname(path))
  on.exit(unlink(tmp), add = TRUE)
  fwrite(x, tmp, sep = "\t", quote = FALSE, na = "NA")
  if (!file.rename(tmp, path)) stop("Atomic rename failed: ", path)
}
slug <- function(x) gsub("_+", "_", gsub("[^A-Za-z0-9]+", "_", x))

d <- fread(input, showProgress = TRUE)
required <- c("study_id", "analysis_level", "cell_type", "threshold", "method",
              "model_status", "tissue", "gene", "log2_fold_change", "standard_error")
if (length(miss <- setdiff(required, names(d)))) stop("Missing columns: ", paste(miss, collapse = ", "))
expected <- list(method = "edgeR", analysis_level = "target_subtype", threshold = 50,
                 model_status = "PASS", tissue = "Tumor")
for (nm in names(expected)) {
  bad <- unique(d[[nm]][is.na(d[[nm]]) | d[[nm]] != expected[[nm]]])
  if (length(bad) || anyNA(d[[nm]])) stop("Input violates fixed filter for ", nm)
}
if (any(d$study_id == "GSE264426", na.rm = TRUE)) stop("GSE264426/TdLN is present in tumor input")
d <- d[is.finite(log2_fold_change) & is.finite(standard_error) & standard_error > 0 &
       !is.na(study_id) & !is.na(cell_type) & !is.na(gene)]
setorder(d, cell_type, gene, study_id)

elig <- d[, .(n_rows = .N, n_studies = uniqueN(study_id)), by = .(analysis_level, cell_type, method, gene)]
elig[, eligible := n_studies >= opts$`min-studies`]
elig[, eligibility_reason := fifelse(eligible, "eligible", "fewer_than_minimum_unique_studies")]
setorder(elig, cell_type, gene)
atomic_fwrite(elig, file.path(out, "diagnostics", "cell_type_and_gene_eligibility.tsv"))
eligible_ct <- elig[eligible == TRUE, .(n_eligible_genes = .N, max_studies = max(n_studies)), by = cell_type]
eligible_ct <- eligible_ct[n_eligible_genes > 0]

fit_gene <- function(gene_name, dd) {
  x <- dd[gene == gene_name]
  if (uniqueN(x$study_id) < opts$`min-studies`) return(NULL)
  tryCatch({
    m <- metafor::rma.uni(yi = x$log2_fold_change, sei = x$standard_error,
                          method = "REML", test = "knha")
    pr <- predict(m)
    est <- as.numeric(m$b[1L]); signs <- sign(x$log2_fold_change)
    data.table(
      analysis_level = "target_subtype", cell_type = x$cell_type[1L], method = "edgeR",
      threshold = 50L, model_status = "PASS", tissue = "Tumor", gene = gene_name,
      pooled_log2_fold_change = est, standard_error = m$se, ci_lower = m$ci.lb,
      ci_upper = m$ci.ub, prediction_interval_lower = pr$pi.lb,
      prediction_interval_upper = pr$pi.ub, p_value = m$pval, tau2 = m$tau2,
      i2_percent = m$I2, q_statistic = m$QE, q_p_value = m$QEp,
      n_studies = uniqueN(x$study_id), n_positive = sum(signs > 0), n_negative = sum(signs < 0),
      direction_consistency = mean(signs == sign(est)),
      all_studies_same_direction = length(unique(signs[signs != 0])) <= 1L,
      evidence_tier = ifelse(uniqueN(x$study_id) >= 5L, "main_evidence_candidate", "exploratory_3_to_4_studies"),
      analysis_role = "supplementary_single_gene_meta",
      study_ids = paste(sort(unique(x$study_id)), collapse = ";"), error = NA_character_
    )
  }, error = function(e) data.table(cell_type = x$cell_type[1L], gene = gene_name,
                                     n_studies = uniqueN(x$study_id), error = conditionMessage(e)))
}

all_failures <- list(); completed <- character()
for (ct in eligible_ct$cell_type) {
  stem <- slug(ct)
  result_path <- file.path(out, "per_cell_type", paste0(stem, "_gene_meta.tsv"))
  failure_path <- file.path(out, "per_cell_type", paste0(stem, "_fit_failures.tsv"))
  if (file.exists(result_path) && file.exists(failure_path)) {
    completed <- c(completed, ct)
    next
  }
  dd <- d[cell_type == ct]
  genes <- sort(elig[cell_type == ct & eligible == TRUE, gene])
  chunks <- split(genes, ceiling(seq_along(genes) / opts$`chunk-size`))
  worker <- function(gs) rbindlist(lapply(gs, fit_gene, dd = dd), fill = TRUE)
  pieces <- if (.Platform$OS.type != "windows" && opts$cores > 1L) {
    parallel::mclapply(chunks, worker, mc.cores = min(opts$cores, length(chunks)), mc.preschedule = TRUE)
  } else lapply(chunks, worker)
  z <- rbindlist(pieces, fill = TRUE)
  failures <- z[!is.na(error), .(cell_type, gene, n_studies, error)]
  results <- z[is.na(error)]
  if ("error" %in% names(results)) results[, error := NULL]
  if (!nrow(failures)) failures <- data.table(cell_type = character(), gene = character(), n_studies = integer(), error = character())
  setorder(results, cell_type, gene)
  results[, fdr := p.adjust(p_value, method = "BH"), by = .(analysis_level, cell_type, method)]
  setcolorder(results, c(setdiff(names(results), "fdr"), "fdr"))
  atomic_fwrite(results, result_path)
  atomic_fwrite(failures, failure_path)
  completed <- c(completed, ct)
}

result_files <- file.path(out, "per_cell_type", paste0(slug(eligible_ct$cell_type), "_gene_meta.tsv"))
failure_files <- file.path(out, "per_cell_type", paste0(slug(eligible_ct$cell_type), "_fit_failures.tsv"))
combined <- rbindlist(lapply(result_files, fread), fill = TRUE)
failures <- rbindlist(lapply(failure_files, fread), fill = TRUE)
setorder(combined, cell_type, gene)
setorder(failures, cell_type, gene)
atomic_fwrite(combined, file.path(out, "combined", "edgeR_target_subtype_t50_PASS_tumor_gene_meta.tsv"))
atomic_fwrite(failures, file.path(out, "diagnostics", "meta_fit_failures.tsv"))

git_dir <- "/home/gaojs/0_from_s1/1_Project/2_scFactorial"
git_head <- tryCatch(system2("git", c("-C", git_dir, "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE), error = function(e) NA_character_)
git_dirty <- tryCatch(system2("git", c("-C", git_dir, "status", "--porcelain"), stdout = TRUE, stderr = FALSE), error = function(e) character())
info <- file.info(input)
manifest <- data.table(manifest_key = c("input", "input_size_bytes", "input_mtime", "input_md5", "git_head",
                                     "git_dirty_entries", "R_version", "metafor_version", "data.table_version",
                                     "method", "analysis_level", "threshold", "model_status", "tissue",
                                     "min_studies", "workers", "chunk_size", "started_at", "finished_at",
                                     paste0("checkpoint_", slug(eligible_ct$cell_type))),
                       value = c(input, info$size, format(info$mtime, tz = "UTC"), unname(tools::md5sum(input)),
                                 git_head[1L], length(git_dirty), as.character(getRversion()),
                                 as.character(packageVersion("metafor")), as.character(packageVersion("data.table")),
                                 "edgeR", "target_subtype", "50", "PASS", "Tumor", opts$`min-studies`, opts$cores,
                                 opts$`chunk-size`, format(started, tz = "UTC"), format(Sys.time(), tz = "UTC"),
                                 rep("complete", nrow(eligible_ct))))
atomic_fwrite(manifest, file.path(out, "manifests", "run_manifest.tsv"))

summary <- combined[, .(fitted_genes = .N, significant_fdr_0_05 = sum(fdr < 0.05, na.rm = TRUE),
                        same_direction = sum(all_studies_same_direction, na.rm = TRUE),
                        median_i2_percent = median(i2_percent, na.rm = TRUE)), by = .(cell_type, n_studies, evidence_tier)]
report <- c("# scTIMEcomb 合格细胞类型单基因 Meta 分析报告", "",
            "本分析是补充性单基因 Meta，不替代论文主分析。模型为 REML 随机效应模型，并使用 Knapp–Hartung 检验。FDR 在每个细胞类型内独立进行 BH 校正。", "",
            "## 结果概览", "", "| 细胞类型 | 研究数 | 证据层级 | 成功拟合 | FDR < 0.05 | 全部研究同向 | I² 中位数 |",
            "|---|---:|---|---:|---:|---:|---:|",
            apply(summary, 1L, function(x) sprintf("| %s | %s | %s | %s | %s | %s | %.2f |", x[1], x[2], x[3], x[4], x[5], x[6], as.numeric(x[7]))),
            "", sprintf("拟合失败 %d 个；详情见 `diagnostics/meta_fit_failures.tsv`。", nrow(failures)), "",
            "Macrophage 的 5 研究结果标记为主要证据候选；仅含 3–4 个研究的结果均为探索性补充证据。预测区间、τ²、I² 与 Q 检验用于呈现研究间异质性。")
writeLines(report, file.path(out, "scTIMEcomb_single_gene_meta_report_zh.md"), useBytes = TRUE)
message("Completed: ", nrow(combined), " successful fits; ", nrow(failures), " failures")
