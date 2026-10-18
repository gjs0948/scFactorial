#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE)
pkgload::load_all(".", quiet = TRUE)
root <- Sys.getenv("SCFACTORIAL_PROJECT_FILES", "/home/gaojs/0_from_s1/1_Project/2_scFactorial_project_files")
study <- Sys.getenv("SCFACTORIAL_STUDY", "GSE167192")
threshold <- as.integer(Sys.getenv("SCFACTORIAL_MIN_CELLS", "50"))
major_only <- tolower(Sys.getenv("SCFACTORIAL_MAJOR_ONLY", "false")) %in% c("true", "1", "yes")
design <- read.delim(file.path(root, "02_reference_inputs/study_design/study_design.tsv"), check.names = FALSE)
sd <- design[design$study_id == study, , drop = FALSE]
if (!nrow(sd) || length(unique(sd$data_path)) != 1L || !file.exists(sd$data_path[[1L]])) stop("Invalid study design/input")
out <- file.path(root, "results/native_labels_v3_20261016/pilot", study, paste0("threshold_", threshold))
for (d in c("pseudobulk", "design_audit", "gene_interaction", "program_interaction", "manifests")) dir.create(file.path(out, d), recursive = TRUE, showWarnings = FALSE)
write_tsv <- function(x, p) write.table(x, p, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
seu <- readRDS(sd$data_path[[1L]]); md <- seu[[]]
req <- c("sample", "ImmGenData_labels_major", "ImmGenData_labels_minor")
if (length(setdiff(req, names(md)))) stop("Missing native label column")
counts <- scFactorial:::.scf_get_assay_counts(seu, "RNA")
if (!identical(colnames(counts), rownames(md))) counts <- counts[, rownames(md), drop = FALSE]
sample_data <- data.frame(sample = sd$sample_id, factor_A = as.character(sd$factor_A) == "1", factor_B = as.character(sd$factor_B) == "1", condition_input = sd$group, subject_id = sd$subject_id, stringsAsFactors = FALSE)
run_layer <- function(layer, col) {
  labs <- as.character(md[[col]]); audits <- effects <- list(); ai <- ei <- 0L
  for (label in sort(unique(labs))) {
    cells <- which(labs == label); sm <- as.character(md$sample[cells])
    pb <- counts[, cells, drop = FALSE] %*% Matrix::sparseMatrix(i = seq_along(cells), j = match(sm, sample_data$sample), x = 1, dims = c(length(cells), nrow(sample_data)), dimnames = list(NULL, sample_data$sample))
    pb <- as(pb, "dgCMatrix"); pb@x <- round(pb@x); rownames(pb) <- rownames(counts)
    md_label <- sample_data; md_label$n_cells <- as.integer(table(factor(sm, levels = sample_data$sample)))
    fit_input <- tryCatch(scFactorial::pseudobulk_from_matrix(pb, md_label, celltype = label, sample_col = "sample", factor_a_col = "factor_A", factor_b_col = "factor_B", independent_samples = TRUE, independence_source = "user confirmation 2026-10-16", n_cells_col = "n_cells", min_cells_per_sample = threshold, min_samples_per_condition = 3L, verbose = FALSE), error = function(e) e)
    ai <- ai + 1L; audits[[ai]] <- if (inherits(fit_input, "error")) data.frame(celltype = label, audit_status = "STOP", reason = conditionMessage(fit_input)) else fit_input$design_audit
    if (inherits(fit_input, "error") || !label %in% fit_input$retained_celltypes) next
    saveRDS(fit_input, file.path(out, "pseudobulk", paste0(layer, "_", make.names(label), ".rds")))
    for (engine in c("edgeR", "DESeq2")) {
      fit <- tryCatch(scFactorial::fit_interaction(fit_input, method = engine, verbose = FALSE), error = function(e) e)
      if (inherits(fit, "error")) next
      ei <- ei + 1L; tab <- as.data.frame(fit); tab$analysis_level <- layer; tab$cell_label <- label; tab$engine <- engine; effects[[ei]] <- tab
      write_tsv(tab, file.path(out, "gene_interaction", paste0(layer, "_", make.names(label), "_", engine, ".tsv")))
      saveRDS(fit, file.path(out, "gene_interaction", paste0(layer, "_", make.names(label), "_", engine, ".rds")))
    }
  }
  list(audit = dplyr::bind_rows(audits), effects = if (length(effects)) dplyr::bind_rows(effects) else data.frame())
}
major <- run_layer("major", "ImmGenData_labels_major")
minor <- if (major_only) list(audit = data.frame(), effects = data.frame()) else run_layer("minor", "ImmGenData_labels_minor")
write_tsv(major$audit, file.path(out, "design_audit/major_audit.tsv")); write_tsv(minor$audit, file.path(out, "design_audit/minor_audit.tsv"))
if (nrow(major$effects)) write_tsv(major$effects, file.path(out, "gene_interaction/major_all_engines.tsv"))
if (nrow(minor$effects)) write_tsv(minor$effects, file.path(out, "gene_interaction/minor_all_engines.tsv"))
manifest <- data.frame(study_id = study, labels = "ImmGenData_labels_major;ImmGenData_labels_minor", threshold = threshold, engines = "edgeR;DESeq2", gene_meta_source = "DESeq2_unshrunk_lfcSE", program_status = "not_run_minor_has_no_primary_stratum", completed_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE))
write_tsv(manifest, file.path(out, "manifests/pilot_manifest.tsv")); capture.output(sessionInfo(), file = file.path(out, "manifests/sessionInfo.txt"))
message("Native pilot written to ", normalizePath(out, mustWork = FALSE))
