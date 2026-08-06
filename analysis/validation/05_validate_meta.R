#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
study <- if (length(args) >= 1L) args[[1L]] else "cross_study"
source("analysis/validation/helpers.R")
output_dir <- validation_output_dir(study, "meta")

study_ids <- c("GSE167192", "GSE180296", "GSE207029")
legacy_paths <- file.path("test", paste0(study_ids, "_interaction_results.rds"))
if (any(!file.exists(legacy_paths))) {
  stop("Missing legacy effect sources: ", paste(legacy_paths[!file.exists(legacy_paths)], collapse = ", "), ".", call. = FALSE)
}

standardize <- function(x) {
  data.frame(
    gene = x$gene,
    base_mean = x$baseMean,
    log2_fold_change = x$log2FoldChange,
    standard_error = x$lfcSE,
    statistic = x$stat,
    p_value = x$pvalue,
    fdr = x$padj,
    stringsAsFactors = FALSE
  )
}
legacy <- lapply(legacy_paths, readRDS)
names(legacy) <- study_ids
celltype <- "Macrophages"
if (!all(vapply(legacy, function(x) celltype %in% names(x), logical(1)))) {
  stop("Configured studies do not all contain ", celltype, ".", call. = FALSE)
}
common_genes <- Reduce(intersect, lapply(legacy, function(x) x[[celltype]]$res_interaction$gene))
gene_limit <- as.integer(Sys.getenv("SCFACTORIAL_META_GENE_LIMIT", unset = "40"))
common_genes <- head(common_genes, gene_limit)
if (length(common_genes) == 0L) stop("No common genes are available for meta validation.", call. = FALSE)

interactions <- Map(function(study_result, study_id) {
  fit <- study_result[[celltype]]
  effects <- list(
    main_a = standardize(fit$res_icb),
    main_b = standardize(fit$res_partner),
    interaction = standardize(fit$res_interaction)
  )
  effects <- lapply(effects, function(x) x[x$gene %in% common_genes, , drop = FALSE])
  coldata <- as.data.frame(fit$coldata, stringsAsFactors = FALSE)
  sample_data <- data.frame(
    sample = as.character(coldata$sample),
    condition = ifelse(as.logical(coldata$ICB), ifelse(as.logical(coldata$Partner), "Combination", "ConditionA"), ifelse(as.logical(coldata$Partner), "ConditionB", "Control")),
    ConditionA = as.logical(coldata$ICB),
    ConditionB = as.logical(coldata$Partner),
    n_cells = NA_integer_,
    stringsAsFactors = FALSE
  )
  current_fit <- list(
    model = fit$dds,
    transform = fit$vst,
    coefficient_names = c(main_a = "ICB_TRUE_vs_FALSE", main_b = "Partner_TRUE_vs_FALSE", interaction = "ICBTRUE.PartnerTRUE"),
    effects = effects
  )
  scFactorial:::.new_interaction_result(
    method = "DESeq2",
    design_formula = ~ ConditionA * ConditionB,
    sample_data = sample_data,
    celltype_results = stats::setNames(list(current_fit), celltype),
    failures = data.frame(celltype = character(), stage = character(), error = character()),
    pseudobulk_qc = data.frame(celltype = celltype, retained = TRUE),
    parameters = list(validation_source = study_id)
  )
}, legacy, study_ids)
names(interactions) <- study_ids

meta <- scFactorial::meta_interaction(interactions, min_studies = 3L, celltypes = celltype, verbose = FALSE)
result <- meta$celltype_results[[celltype]]
direct_checks <- lapply(head(result$summary$gene, 5L), function(gene) {
  data <- result$study_data[result$study_data$gene == gene, , drop = FALSE]
  direct <- metafor::rma(yi = data$effect, sei = data$standard_error, slab = data$study, method = "REML")
  observed <- result$summary[result$summary$gene == gene, , drop = FALSE]
  data.frame(
    gene = gene,
    effect_matches = isTRUE(all.equal(observed$consensus_effect, as.numeric(direct$b), tolerance = 1e-12)),
    se_matches = isTRUE(all.equal(observed$standard_error, as.numeric(direct$se), tolerance = 1e-12)),
    p_matches = isTRUE(all.equal(observed$p_value, as.numeric(direct$pval), tolerance = 1e-12)),
    stringsAsFactors = FALSE
  )
})
direct_checks <- do.call(rbind, direct_checks)
checks <- data.frame(
  check = c("object_status", "study_contract", "celltype_availability", "meta_schema", "bh_exact", "direct_metafor", "leave_one_out"),
  passed = c(
    meta$status %in% c("PASS", "PARTIAL"),
    identical(meta$study_ids, study_ids),
    nrow(meta$celltype_availability) == 1L && meta$celltype_availability$n_studies == 3L && meta$celltype_availability$eligible,
    all(c("consensus_effect", "ci_lower", "ci_upper", "tau2", "i2", "h2", "qe", "direction_consistency", "n_studies") %in% names(result$summary)),
    isTRUE(all.equal(result$summary$fdr, stats::p.adjust(result$summary$p_value, method = "BH"), tolerance = 0)),
    all(direct_checks$effect_matches & direct_checks$se_matches & direct_checks$p_matches),
    all(vapply(result$leave_one_out, function(x) length(x$estimate), integer(1)) == 3L)
  ),
  stringsAsFactors = FALSE
)
summary <- data.frame(study = study, status = meta$status, source_studies = length(study_ids), celltype = celltype, fitted_genes = nrow(result$summary), stringsAsFactors = FALSE)
write_validation_artifacts(output_dir, "meta", meta, summary)
utils::write.csv(direct_checks, file.path(output_dir, "meta_direct_checks.csv"), row.names = FALSE)
write_validation_checks(output_dir, "meta", checks)
message("Meta validation passed. Results written to ", output_dir)
