#!/usr/bin/env Rscript
# Run with the desired scFactorial library explicitly selected via --library=.
options(stringsAsFactors = FALSE)
args <- commandArgs(trailingOnly = TRUE)
script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
root <- dirname(dirname(script))
base <- file.path(dirname(root), "2_scFactorial_project_files")
opt <- list(output = file.path(root, "results", "GSE217160_matrix_input_example"),
  library = "", bundle = file.path(base, "results/harmonized_pseudobulk_v2/per_study/GSE217160/pseudobulk_target_subtype.rds"),
  design = file.path(base, "study_design.tsv"),
  registry = file.path(base, "results/fixed_program_interaction_v2/manifests/fixed_program_registry.tsv"))
for (arg in args) {
  if (!grepl("^--[^=]+=", arg)) stop("Use --name=value options.")
  key <- sub("=.*$", "", sub("^--", "", arg))
  if (!key %in% names(opt)) stop("Unknown option: ", key)
  opt[[key]] <- sub("^--[^=]+=", "", arg)
}
if (nzchar(opt$library)) .libPaths(c(normalizePath(opt$library, mustWork = TRUE), .libPaths()))
suppressPackageStartupMessages(library(scFactorial))
for (fun in c("audit_sample_design", "pseudobulk_from_matrix")) {
  if (!fun %in% getNamespaceExports("scFactorial")) stop("Install current source: missing ", fun)
}
out <- opt$output
dir.create(out, recursive = TRUE, showWarnings = FALSE)
for (sub in c("inputs", "results", "plots", "provenance", "source_snapshot"))
  dir.create(file.path(out, sub), showWarnings = FALSE)
read_tsv <- function(p) utils::read.delim(p, check.names = FALSE, quote = "", na.strings = "NA")
write_tsv <- function(x, path) utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
started <- Sys.time()
bundle <- readRDS(opt$bundle)
mat <- bundle$counts$Macrophage
if (is.null(mat)) stop("Bundle has no Macrophage counts.")
design <- read_tsv(opt$design)
design <- design[design$study_id == "GSE217160", , drop = FALSE]
design <- design[match(colnames(mat), design$sample_id), , drop = FALSE]
if (anyNA(design$sample_id) || anyDuplicated(design$sample_id)) stop("Design/matrix IDs disagree.")
cc <- bundle$cell_counts[bundle$cell_counts$cell_type == "Macrophage", , drop = FALSE]
metadata <- design[c("sample_id", "factor_A", "factor_B", "subject_id")]
metadata$n_cells <- cc$n_cells[match(metadata$sample_id, cc$sample)]
if (!all(grepl("Confirmed independent", design$independence_status, fixed = TRUE)))
  stop("This example requires the recorded independent-sampling confirmation.")
declaration <- paste(unique(paste(design$design_confirmation_source, design$design_confirmation_date)), collapse = "; ")
# The design has no per-sample batch IDs: preserve that limitation explicitly,
# rather than supplying an invented batch label or claiming batch adjustment.
write_tsv(design, file.path(out, "inputs", "design_confirmation_record.tsv"))
write_tsv(metadata, file.path(out, "inputs", "sample_metadata.tsv"))
connection <- gzfile(file.path(out, "inputs", "counts.tsv.gz"), "wt")
write_tsv(data.frame(gene = rownames(mat), as.matrix(mat), check.names = FALSE), connection)
close(connection)
rm(bundle); gc(FALSE)
# Read the exported text inputs back: the same public entry path used by users.
input <- read_tsv(file.path(out, "inputs", "counts.tsv.gz"))
counts <- as.matrix(input[-1]); rownames(counts) <- input$gene
metadata <- read_tsv(file.path(out, "inputs", "sample_metadata.tsv"))
audit <- audit_sample_design(metadata, independent_samples = TRUE,
  independence_source = declaration, celltype = "Macrophage", verbose = FALSE)
stopifnot(audit$audit_status == "PASS", nrow(metadata) == 16L,
  all(unlist(audit$audit[c("n_control", "n_condition_a", "n_condition_b", "n_combination")]) == 4L))
write_tsv(as.data.frame(audit), file.path(out, "results", "design_audit.tsv"))
write_tsv(get_qc(audit), file.path(out, "results", "design_checks.tsv"))
save_scfactorial(audit, file.path(out, "results", "design_audit.rds"))
pb <- pseudobulk_from_matrix(counts, metadata, celltype = "Macrophage",
  independent_samples = TRUE, independence_source = declaration, verbose = FALSE)
write_tsv(pb$sample_qc, file.path(out, "results", "sample_qc.tsv"))
save_scfactorial(pb, file.path(out, "results", "pseudobulk.rds"))
edge <- fit_interaction(pb, method = "edgeR", verbose = FALSE)
if (edge$status != "PASS") stop("edgeR fit failed: ", paste(edge$failures$error, collapse = "; "))
gene <- get_effects(edge)$Macrophage
write_tsv(gene, file.path(out, "results", "edgeR_gene_interaction.tsv"))
save_scfactorial(edge, file.path(out, "results", "edgeR_interaction.rds"))
message("edgeR complete: ", nrow(gene), " genes.")
deseq <- fit_interaction(pb, method = "DESeq2", verbose = FALSE)
if (deseq$status != "PASS") stop("DESeq2 fit failed: ", paste(deseq$failures$error, collapse = "; "))
dgene <- get_effects(deseq)$Macrophage
write_tsv(dgene, file.path(out, "results", "DESeq2_gene_interaction.tsv"))
save_scfactorial(deseq, file.path(out, "results", "DESeq2_interaction.rds"))
registry <- read_tsv(opt$registry)
if (nrow(registry) != 438L) stop("Expected frozen 438-program registry.")
applicable <- registry$source_celltype %in% c("all-cells", "leukocyte", "Mac", "Macrophage")
sets <- stats::setNames(strsplit(registry$genes[applicable], ";", fixed = TRUE), registry$program_id[applicable])
write_tsv(registry[applicable, ], file.path(out, "inputs", "applicable_program_registry.tsv"))
score <- score_programs(pb, sets, method = "GSVA", verbose = FALSE)
program <- fit_program_interaction(score, inference_scale = "z", verbose = FALSE)
if (program$status != "PASS") stop("Program fit failed.")
effects <- get_program_effects(program)
write_tsv(effects, file.path(out, "results", "GSVA_program_interaction.tsv"))
write_tsv(as.data.frame(score), file.path(out, "results", "GSVA_program_scores.tsv"))
write_tsv(score$coverage, file.path(out, "results", "program_coverage.tsv"))
save_scfactorial(score, file.path(out, "results", "program_scores.rds"))
save_scfactorial(program, file.path(out, "results", "program_interaction.rds"))

# Compare full numeric outputs with the historical per-study analysis.
comparisons <- list()
compare <- function(current, historical, key, label, columns) {
  old <- read_tsv(historical)
  same_keys <- !anyDuplicated(current[[key]]) && !anyDuplicated(old[[key]]) &&
    setequal(current[[key]], old[[key]])
  aligned <- old[match(current[[key]], old[[key]]), , drop = FALSE]
  for (column in columns) {
    x <- current[[column]]; y <- aligned[[column]]
    finite <- is.finite(x) & is.finite(y)
    missing_agrees <- identical(is.na(x), is.na(y)) && identical(is.infinite(x), is.infinite(y))
    error <- if (any(finite)) max(abs(x[finite] - y[finite])) else NA_real_
    same <- same_keys && missing_agrees && isTRUE(all.equal(x, y, tolerance = 1e-8, check.attributes = FALSE))
    comparisons[[length(comparisons) + 1L]] <<- data.frame(analysis = label, column,
      same_keys, n_current = nrow(current), n_historical = nrow(old), max_absolute_difference = error,
      all_equal_relative_tolerance_1e8 = same)
  }
}
historical <- file.path(base, "results", "gene_interaction_v2", "per_study", "GSE217160", "target_subtype")
columns <- c("log2_fold_change", "standard_error", "ci_lower", "ci_upper", "p_value", "fdr",
  "adjusted_mean_control", "adjusted_mean_icb", "adjusted_mean_partner", "adjusted_mean_combination")
compare(gene, file.path(historical, "macrophage_t50_edger.tsv"), "gene", "edgeR", columns)
compare(dgene, file.path(historical, "macrophage_t50_deseq2.tsv"), "gene", "DESeq2", columns)
compare(effects, file.path(base, "results/fixed_program_interaction_v2/per_study/GSE217160/target_subtype/macrophage_t50_gsva_effects.tsv"),
  "program_id", "GSVA_limma", c("effect", "standard_error", "p_value", "fdr"))
comparison <- do.call(rbind, comparisons)
write_tsv(comparison, file.path(out, "results", "historical_numeric_comparison.tsv"))

# Four-group observed values, adjusted estimates, and interaction effect plots.
md <- pb$celltype_sample_data$Macrophage
group <- factor(md$condition, levels = c("Control", "ConditionA", "ConditionB", "Combination"))
labels <- c("Control", "ICB", "Partner", "Combination")
cols <- c("#687782", "#3677AD", "#D18A37", "#9E4F76")
grDevices::pdf(file.path(out, "plots", "four_group_gene_expression.pdf"), width = 9, height = 4)
par(mfrow = c(1, 2), mar = c(6, 4, 3, 1))
norm <- edge$celltype_results$Macrophage$normalization
raw <- pb$counts$Macrophage
for (g in intersect(c("Cxcl9", "H2-Ab1"), gene$gene)) {
  observed <- as.numeric(raw[g, ]) / norm$effective_library_size * 1e6
  means <- as.numeric(gene[match(g, gene$gene), c("adjusted_mean_control", "adjusted_mean_icb", "adjusted_mean_partner", "adjusted_mean_combination")])
  plot(as.integer(group), log2(observed + 1), xaxt = "n", pch = 16,
    col = cols[group], xlab = "", ylab = "log2(CPM + 1)", main = g,
    ylim = range(log2(c(observed, means) + 1)))
  axis(1, 1:4, labels, las = 2)
  points(1:4, log2(means + 1), pch = 18, cex = 1.7)
  legend("topleft", c("Observed sample", "Model adjusted mean"), pch = c(16, 18), cex = .65, bty = "n")
}
grDevices::dev.off()
grDevices::pdf(file.path(out, "plots", "interaction_overview.pdf"), width = 10, height = 5)
par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
plot(gene$log2_fold_change, -log10(pmax(gene$fdr, .Machine$double.xmin)), pch = 16, cex = .35,
  col = ifelse(gene$fdr < .05, "#9E4F7680", "#68778230"),
  xlab = "Interaction log2 fold change", ylab = "-log10(FDR)", main = "edgeR interaction")
abline(v = 0, h = -log10(.05), lty = 2, col = "grey60")
common <- merge(gene[c("gene", "log2_fold_change")], dgene[c("gene", "log2_fold_change")], by = "gene")
plot(common$log2_fold_change.x, common$log2_fold_change.y, pch = 16, cex = .35, col = "#3677AD40",
  xlab = "edgeR interaction log2FC", ylab = "DESeq2 interaction log2FC", main = "Method sensitivity")
abline(a = 0, b = 1, lty = 2)
grDevices::dev.off()
grDevices::pdf(file.path(out, "plots", "four_group_program_scores.pdf"), width = 7, height = 5)
pid <- "literature__all_cells__all_ros_response"
if (!pid %in% rownames(score$z_scores$Macrophage)) pid <- rownames(score$z_scores$Macrophage)[1]
values <- score$z_scores$Macrophage[pid, ]
boxplot(values ~ group, names = labels, col = paste0(cols, "40"), outline = FALSE,
  ylab = "Within-study standardized GSVA score", main = "Illustrative program: ROS response")
stripchart(values ~ group, vertical = TRUE, method = "stack", add = TRUE, pch = 16, col = "#222222")
grDevices::dev.off()

sources <- c(list.files(file.path(root, "R"), full.names = TRUE), file.path(root, c("DESCRIPTION", "NAMESPACE")), script)
sources <- normalizePath(sources)
write_tsv(data.frame(path = sources, md5 = unname(tools::md5sum(sources))), file.path(out, "provenance", "source_md5.tsv"))
invisible(file.copy(sources, file.path(out, "source_snapshot"), overwrite = TRUE))
input_paths <- c(opt$bundle, opt$design, opt$registry,
  file.path(out, "inputs", c("counts.tsv.gz", "sample_metadata.tsv")))
write_tsv(data.frame(path = normalizePath(input_paths), md5 = unname(tools::md5sum(input_paths))),
  file.path(out, "provenance", "input_md5.tsv"))
capture.output(sessionInfo(), file = file.path(out, "provenance", "sessionInfo.txt"))
capture.output(utils::packageDescription("scFactorial"), file = file.path(out, "provenance", "installed_package.txt"))
manifest <- data.frame(key = c("package_version", "package_library", "source_root", "started_at_utc", "finished_at_utc",
  "independence_source", "batch_status", "n_gene_edgeR", "n_gene_DESeq2", "n_programs", "numeric_comparisons_passed"),
  value = c(as.character(packageVersion("scFactorial")), find.package("scFactorial"), root,
    format(started, tz = "UTC", usetz = TRUE), format(Sys.time(), tz = "UTC", usetz = TRUE),
    declaration, "batch IDs unavailable; not assessed or adjusted by this interface",
    nrow(gene), nrow(dgene), nrow(effects), paste(sum(comparison$all_equal_relative_tolerance_1e8), nrow(comparison), sep = "/")))
write_tsv(manifest, file.path(out, "provenance", "run_manifest.tsv"))
reproduction <- c(
  "#!/usr/bin/env Rscript",
  "args <- commandArgs(trailingOnly = TRUE)",
  "lib <- grep('^--library=', args, value = TRUE)",
  "if (length(lib)) .libPaths(c(sub('^--library=', '', lib[1]), .libPaths()))",
  "library(scFactorial)",
  "script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE)[1])",
  "root <- dirname(normalizePath(script))",
  "read <- function(p) read.delim(p, check.names = FALSE, quote = '')",
  "x <- read(file.path(root, 'inputs', 'counts.tsv.gz'))",
  "counts <- as.matrix(x[-1]); rownames(counts) <- x$gene",
  "md <- read(file.path(root, 'inputs', 'sample_metadata.tsv'))",
  paste0("source <- ", deparse(declaration)),
  "pb <- pseudobulk_from_matrix(counts, md, celltype = 'Macrophage', independent_samples = TRUE, independence_source = source)",
  "fit <- fit_interaction(pb, method = 'edgeR')",
  "out <- file.path(root, 'reproduced'); dir.create(out, showWarnings = FALSE)",
  "write.table(pb$design_audit, file.path(out, 'design_audit.tsv'), sep = '\\t', row.names = FALSE, quote = FALSE)",
  "write.table(get_effects(fit)$Macrophage, file.path(out, 'edgeR_gene_interaction.tsv'), sep = '\\t', row.names = FALSE, quote = FALSE)",
  "save_scfactorial(fit, file.path(out, 'edgeR_interaction.rds'))")
writeLines(reproduction, file.path(out, "reproduce_from_exported_inputs.R"))
writeLines(c("# GSE217160 Macrophage matrix-input example", "",
  "Read exported raw counts and sample_metadata using the public pseudobulk_from_matrix interface.",
  "Design: independent-sampling declaration from the saved user confirmation, 4 samples/group, >=50 cells/sample, PASS.",
  "Batch labels unavailable: no batch assessment or adjustment is claimed.",
  paste0("Genes: edgeR=", nrow(gene), ", DESeq2=", nrow(dgene), "; GSVA programs=", nrow(effects), "."),
  paste0("Historical numeric comparisons passing: ", sum(comparison$all_equal_relative_tolerance_1e8), "/", nrow(comparison), "."),
  "Input/output tables, S3 results, plots and provenance are in the corresponding subdirectories.",
  "Match to historical outputs verifies implementation agreement, not calibration of the QLF-derived SE/CI or biological validation.",
  "Interaction sign is not therapeutic benefit or pharmacological synergy.",
  "For a self-contained gene rerun, use reproduce_from_exported_inputs.R --library=/path/to/installed/library (only exported text inputs are needed).",
  "For the full regression including GSVA and DESeq2, use analysis/run_matrix_input_example.R from the source tree."),
  file.path(out, "README.md"))
if (!all(comparison$all_equal_relative_tolerance_1e8)) stop("Historical comparison differences saved; inspect historical_numeric_comparison.tsv.")
message("Completed example: ", normalizePath(out))
