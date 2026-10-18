V2_STUDY_ORDER <- c("GSE167192", "GSE217160", "GSE180296", "GSE264426",
                    "GSE295974", "GSE207029", "GSE300712")
V2_THRESHOLDS <- c(20L, 50L, 100L)
V2_GROUPS <- c("Control", "ICB", "Partner", "Combination")
V2_ANNOTATION_VERSION <- "immgen_harmonized_v1.0.0"
V2_PROGRAM_VERSION <- "fixed_programs_harmonized_v2.0.0"
if (!requireNamespace("Matrix", quietly = TRUE)) stop("Matrix is required for pseudobulk aggregation.")

v2_read_tsv <- function(path) utils::read.delim(path, check.names = FALSE,
  stringsAsFactors = FALSE, na.strings = "NA", quote = "")

v2_write_tsv <- function(x, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
  invisible(path)
}

v2_save_rds <- function(x, path, compress = FALSE) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- paste0(path, ".tmp-", Sys.getpid())
  saveRDS(x, temporary, compress = compress)
  if (!file.rename(temporary, path)) stop("Could not atomically install checkpoint: ", path)
  invisible(path)
}

v2_md5 <- function(path) unname(tools::md5sum(path))
v2_split_genes <- function(x) unique(trimws(unlist(strsplit(ifelse(is.na(x), "", x),
  "[,;\n]", perl = TRUE), use.names = FALSE)))
v2_slug <- function(x) {
  x <- iconv(x, to = "ASCII//TRANSLIT"); x[is.na(x)] <- "x"
  x <- tolower(gsub("[^A-Za-z0-9]+", "_", x)); gsub("^_+|_+$", "", x)
}

v2_status <- function(group_counts, design_rank = 4L, residual_df = sum(group_counts) - 4L,
                      model_error = NA_character_) {
  group_counts <- setNames(as.integer(group_counts[V2_GROUPS]), V2_GROUPS)
  if (!is.na(model_error) || anyNA(group_counts) || any(group_counts < 2L) ||
      design_rank < 4L || residual_df <= 0L) {
    return("STOP")
  }
  if (all(group_counts >= 3L)) "PASS" else "EXPLORATORY"
}

v2_blank_inference <- function(x) {
  inferential <- intersect(names(x), c("log2_fold_change", "effect", "standard_error",
    "ci_lower", "ci_upper", "statistic", "test_df", "denominator_df", "p_value", "fdr"))
  for (column in inferential) x[[column]] <- NA_real_
  x
}

v2_program_targets <- function(source_celltype, analysis_level, available) {
  source <- trimws(source_celltype)
  t_leaf <- c("CD8 T", "CD4 T", "Treg", "Other T")
  dc_leaf <- c("cDC1", "cDC2", "pDC", "DC")
  immune_leaf <- c(t_leaf, "Macrophage", dc_leaf, "NK", "NKT", "B cells",
    "B cells, pro", "Basophils", "Eosinophils", "ILC", "Mast cells",
    "Microglia", "Monocytes", "Neutrophils", "Tgd")
  if (analysis_level == "target_subtype") {
    target <- if (source == "all-cells") available else if (source == "leukocyte") {
      intersect(available, immune_leaf)
    } else if (source == "Treg") "Treg" else if (grepl("^(CD8 T cell|CD8-T)", source)) {
      "CD8 T"
    } else if (grepl("^(CD4 T cell|CD4-T|TFH$)", source)) {
      "CD4 T"
    } else if (source %in% c("T", "T cell", "T-naive", "TCM", "TEM", "TRM", "TSCM")) {
      t_leaf
    } else if (source %in% c("Mac", "Macrophage")) "Macrophage" else if (source == "cDC1") {
      "cDC1"
    } else if (source == "cDC2") "cDC2" else if (source == "p-DC") "pDC" else if (
      source %in% c("DC", "MDC", "cDC3", "mo-DC", "Langerhans")) dc_leaf else if (
      grepl("^(NK$|NK-|CD56)", source)) "NK" else character()
  } else {
    target <- if (source == "all-cells") available else if (source == "leukocyte") {
      intersect(available, c("T cells", "Tgd", "Macrophage", "Macrophages", "DC",
        "NK", "NK cells", "NKT", "B cells", "B cells, pro", "Basophils",
        "Eosinophils", "ILC", "Mast cells", "Microglia", "Monocytes", "Neutrophils"))
    } else if (grepl("^(CD4 T cell|CD4-T|CD8 T cell|CD8-T|T$|T cell|T-naive|TCM|TEM|TFH|TRM|TSCM|Treg)", source)) {
      "T cells"
    } else if (source %in% c("Mac", "Macrophage")) c("Macrophage", "Macrophages") else if (
      source %in% c("cDC1", "cDC2", "cDC3", "DC", "MDC", "p-DC", "mo-DC", "Langerhans")) {
      "DC"
    } else if (grepl("^(NK$|NK-|CD56)", source)) c("NK", "NK cells") else character()
  }
  intersect(unique(target), available)
}

v2_build_program_registry <- function(workbook, output_root = NULL) {
  raw <- as.data.frame(readxl::read_excel(workbook, sheet = 1), stringsAsFactors = FALSE)
  required <- c("文献", "文献PubMed链接", "细胞类型", "名称", "物种", "癌种", "基因集")
  if (length(missing <- setdiff(required, names(raw)))) stop("Program workbook missing: ", paste(missing, collapse = ", "))
  raw <- raw[tolower(trimws(raw$物种)) == "mouse", , drop = FALSE]
  if (nrow(raw) != 438L) stop("Frozen mouse registry must contain exactly 438 programs; observed ", nrow(raw))
  genes <- lapply(raw$基因集, v2_split_genes)
  source <- ifelse(grepl("ImmPort", raw$文献, fixed = TRUE), "immport", "literature")
  ids <- make.unique(paste(source, v2_slug(raw$细胞类型), v2_slug(raw$名称), sep = "__"), sep = "__dup")
  registry <- data.frame(program_id = ids, program_name = trimws(raw$名称),
    program_source = source, source_title = raw$文献, source_url = raw$文献PubMed链接,
    source_celltype = trimws(raw$细胞类型), source_species = "mouse", cancer_type = raw$癌种,
    original_gene_count = lengths(genes), genes = vapply(genes, paste, character(1), collapse = ";"),
    analysis_tier = "primary", version = V2_PROGRAM_VERSION,
    workbook_md5 = v2_md5(workbook), stringsAsFactors = FALSE)
  registry$gene_list_md5 <- vapply(registry$genes, function(z) {
    file <- tempfile(); on.exit(unlink(file), add = TRUE); writeLines(z, file); v2_md5(file)
  }, character(1))
  if (!is.null(output_root)) {
    v2_write_tsv(registry, file.path(output_root, "manifests", "fixed_program_registry.tsv"))
    pairs <- utils::combn(seq_len(nrow(registry)), 2L)
    jac <- vapply(seq_len(ncol(pairs)), function(i) {
      a <- genes[[pairs[1L, i]]]; b <- genes[[pairs[2L, i]]]
      length(intersect(a, b)) / length(union(a, b))
    }, numeric(1))
    keep <- jac >= 0.5
    v2_write_tsv(data.frame(program_a = ids[pairs[1L, keep]], program_b = ids[pairs[2L, keep]],
      jaccard = jac[keep]), file.path(output_root, "diagnostics", "program_jaccard_ge_0.5.tsv"))
  }
  attr(registry, "gene_sets") <- setNames(genes, ids)
  registry
}

v2_validate_sidecar <- function(seu, sidecar, study_design, study_id) {
  cells <- colnames(seu); md <- seu[[]]
  if (anyDuplicated(cells) || anyDuplicated(sidecar$cell_barcode)) stop("Duplicate barcode: ", study_id)
  if (!setequal(cells, sidecar$cell_barcode)) stop("Sidecar barcode set differs: ", study_id)
  sidecar <- sidecar[match(cells, sidecar$cell_barcode), , drop = FALSE]
  if (!identical(sidecar$cell_barcode, cells)) stop("Sidecar order differs after exact join: ", study_id)
  if (any(sidecar$annotation_version != V2_ANNOTATION_VERSION)) stop("Annotation version differs: ", study_id)
  sample <- as.character(md$sample)
  expected <- setNames(study_design$total_cells, study_design$sample_id)
  observed <- table(factor(sample, levels = names(expected)))
  if (any(!sample %in% names(expected)) || !identical(as.integer(observed), as.integer(expected))) {
    stop("Sample/cell conservation failed: ", study_id)
  }
  original <- c("ImmGenData_labels_major", "ImmGenData_labels_fine")
  original <- original[original %in% names(md)]
  if (length(original) == 2L) {
    if (!identical(as.character(md[[original[1L]]]), sidecar$celltype_major_original) ||
        !identical(as.character(md[[original[2L]]]), sidecar$celltype_fine_original)) {
      stop("Original SingleR fields differ from frozen sidecar: ", study_id)
    }
  }
  list(sidecar = sidecar, sample = sample,
    audit = data.frame(study_id, n_cells = length(cells), n_samples = length(observed),
      barcode_exact = TRUE, sample_cell_counts_exact = TRUE, original_singler_unchanged = TRUE,
      annotation_version = V2_ANNOTATION_VERSION, stringsAsFactors = FALSE))
}

v2_aggregate_level <- function(counts, labels, samples, sample_data, analysis_level) {
  celltypes <- sort(unique(labels[!is.na(labels) & nzchar(labels)]))
  keys <- interaction(factor(labels, levels = celltypes),
    factor(samples, levels = sample_data$sample), drop = TRUE, lex.order = TRUE)
  key_levels <- levels(keys); valid <- !is.na(keys)
  membership <- Matrix::sparseMatrix(i = which(valid), j = as.integer(keys[valid]), x = 1,
    dims = c(ncol(counts), length(key_levels)), dimnames = list(colnames(counts), key_levels))
  combined <- counts %*% membership
  if (inherits(combined, "Matrix")) combined@x <- round(combined@x)
  output <- setNames(vector("list", length(celltypes)), celltypes)
  cell_counts <- list()
  for (celltype in celltypes) {
    wanted <- paste(celltype, sample_data$sample, sep = ".")
    index <- match(wanted, key_levels)
    mat <- Matrix::Matrix(0, nrow(counts), nrow(sample_data), sparse = TRUE,
      dimnames = list(rownames(counts), sample_data$sample))
    found <- !is.na(index); mat[, found] <- combined[, index[found], drop = FALSE]
    output[[celltype]] <- mat
    cell_counts[[celltype]] <- data.frame(analysis_level, cell_type = celltype,
      sample = sample_data$sample, group = sample_data$group,
      n_cells = as.integer(table(factor(samples[labels == celltype], levels = sample_data$sample))),
      stringsAsFactors = FALSE)
  }
  list(counts = output, cell_counts = do.call(rbind, cell_counts))
}

v2_threshold_audit <- function(cell_counts, thresholds = V2_THRESHOLDS) {
  rows <- list(); k <- 0L
  for (celltype in unique(cell_counts$cell_type)) for (threshold in thresholds) {
    d <- cell_counts[cell_counts$cell_type == celltype, , drop = FALSE]
    retained <- d$n_cells >= threshold
    group_n <- table(factor(d$group[retained], levels = V2_GROUPS))
    design <- cbind(1, c(0,1,0,1), c(0,0,1,1), c(0,0,0,1))[
      match(d$group[retained], V2_GROUPS), , drop = FALSE]
    rank <- if (nrow(design)) qr(design)$rank else 0L
    status <- v2_status(group_n, rank, nrow(design) - rank)
    k <- k + 1L
    rows[[k]] <- data.frame(analysis_level = d$analysis_level[1], cell_type = celltype,
      threshold = threshold, n_control = group_n[1], n_icb = group_n[2],
      n_partner = group_n[3], n_combination = group_n[4], design_rank = rank,
      residual_df = nrow(design) - rank, status,
      reason = if (status == "PASS") "four_groups_at_least_3" else if (status == "EXPLORATORY")
        "four_groups_present_minimum_2" else "group_below_2_or_nonestimable",
      stringsAsFactors = FALSE)
  }
  do.call(rbind, rows)
}

v2_prepare_study <- function(study_id, design, sidecar_root, output_root, force = FALSE) {
  checkpoint <- file.path(output_root, "per_study", study_id, "pseudobulk_complete.tsv")
  if (file.exists(checkpoint) && !force) return(invisible(checkpoint))
  sd <- design[design$study_id == study_id, , drop = FALSE]
  path <- unique(sd$data_path); if (length(path) != 1L || !file.exists(path)) stop("Invalid RDS: ", study_id)
  seu <- readRDS(path)
  sidecar_path <- file.path(sidecar_root, paste0(study_id, "_harmonized_metadata.rds"))
  sidecar <- readRDS(sidecar_path)
  checked <- v2_validate_sidecar(seu, sidecar, sd, study_id); sidecar <- checked$sidecar
  counts <- SeuratObject::LayerData(seu[["RNA"]], layer = "counts")
  if (!identical(colnames(counts), colnames(seu))) stop("RNA count order differs: ", study_id)
  canonical_condition <- c(Control = "Control", ICB = "ConditionA",
    Partner = "ConditionB", Combination = "Combination")
  sample_data <- data.frame(sample = sd$sample_id, group = sd$group,
    condition = unname(canonical_condition[sd$group]),
    ConditionA = as.logical(sd$factor_A), ConditionB = as.logical(sd$factor_B),
    subject_id = sd$subject_id, study_id, tissue = sd$tissue,
    sequenced_fraction = sd$sequenced_fraction,
    batch_status = "not_adjusted_confirmed_not_confounded",
    subject_status = "unique_proxy_study_id_sample_id", stringsAsFactors = FALSE)
  levels <- list(target_subtype = sidecar$celltype_subtype_harmonized,
                 major = sidecar$celltype_major_harmonized)
  audits <- list()
  for (level in names(levels)) {
    aggregated <- v2_aggregate_level(counts, levels[[level]], checked$sample, sample_data, level)
    bundle <- list(study_id = study_id, analysis_level = level, counts = aggregated$counts,
      sample_data = sample_data, cell_counts = aggregated$cell_counts,
      annotation_version = V2_ANNOTATION_VERSION,
      input = list(rds = path, sidecar = sidecar_path))
    v2_save_rds(bundle, file.path(output_root, "per_study", study_id,
      paste0("pseudobulk_", level, ".rds")), compress = FALSE)
    v2_write_tsv(aggregated$cell_counts, file.path(output_root, "per_study", study_id,
      paste0("cell_counts_", level, ".tsv")))
    audits[[level]] <- v2_threshold_audit(aggregated$cell_counts)
  }
  audit <- do.call(rbind, audits); audit$study_id <- study_id
  v2_write_tsv(audit, file.path(output_root, "per_study", study_id, "threshold_audit.tsv"))
  v2_write_tsv(checked$audit, file.path(output_root, "diagnostics", paste0(study_id, "_conservation.tsv")))
  v2_write_tsv(data.frame(study_id, status = "PASS", completed_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE)), checkpoint)
  rm(seu, counts, sidecar); gc(FALSE); invisible(checkpoint)
}

v2_subset_bundle <- function(bundle, celltype, threshold) {
  cc <- bundle$cell_counts[bundle$cell_counts$cell_type == celltype, , drop = FALSE]
  samples <- cc$sample[cc$n_cells >= threshold]
  list(counts = bundle$counts[[celltype]][, samples, drop = FALSE],
       metadata = bundle$sample_data[match(samples, bundle$sample_data$sample), , drop = FALSE], cc = cc)
}

v2_gene_table <- function(fit, metadata, method, study_id, level, celltype, threshold, status, cc) {
  tab <- fit$effects$interaction
  group_n <- table(factor(metadata$group, levels = V2_GROUPS))
  prefix <- data.frame(study_id, analysis_level = level, cell_type = celltype,
    threshold, method, model_status = status,
    sequenced_fraction = unique(metadata$sequenced_fraction)[1L],
    tissue = unique(metadata$tissue)[1L],
    batch_status = "not_adjusted_confirmed_not_confounded",
    subject_status = "unique_proxy_study_id_sample_id", stringsAsFactors = FALSE)
  out <- cbind(prefix[rep(1, nrow(tab)), , drop = FALSE], tab)
  for (i in seq_along(V2_GROUPS)) out[[paste0("n_", tolower(V2_GROUPS[i]))]] <- unname(group_n[i])
  cell_sums <- tapply(cc$n_cells, factor(cc$group, levels = V2_GROUPS), sum)
  for (i in seq_along(V2_GROUPS)) out[[paste0("cells_", tolower(V2_GROUPS[i]))]] <- unname(cell_sums[i])
  out$filter_status <- "filterByExpr_pass"
  out
}

`%||%` <- function(x, y) if (is.null(x)) y else x

v2_run_fgsea <- function(table, pathways, method, seed = 1L) {
  if (method == "edgeR") {
    df <- unique(table$test_df[is.finite(table$test_df)])
    if (length(df) != 1L || df != 1) stop("edgeR directional GSEA requires a 1-df test")
    ranks <- sign(table$log2_fold_change) * sqrt(table$statistic)
    provenance <- "sign(interaction_logFC)*sqrt(QLF);test_df=1"
  } else {
    ranks <- table$statistic; provenance <- "DESeq2_interaction_Wald_statistic"
  }
  names(ranks) <- table$gene; ranks <- sort(ranks[is.finite(ranks) & !duplicated(names(ranks))], decreasing = TRUE)
  set.seed(seed)
  ans <- fgsea::fgsea(pathways = pathways, stats = ranks, minSize = 10L, maxSize = 500L,
    BPPARAM = BiocParallel::SerialParam(progressbar = FALSE))
  ans <- as.data.frame(ans)
  data.frame(pathway = ans$pathway, es = ans$ES, nes = ans$NES, p_value = ans$pval,
    fdr = ans$padj, pathway_size = ans$size,
    leading_edge = vapply(ans$leadingEdge, paste, character(1), collapse = ";"),
    ranking_provenance = provenance, stringsAsFactors = FALSE)
}

v2_pathways <- function(hallmark_gmt, immport_rds, output_root) {
  read_gmt <- function(path) {
    lines <- strsplit(readLines(path), "\t", fixed = TRUE)
    setNames(lapply(lines, function(x) unique(x[-c(1,2)])), vapply(lines, `[[`, character(1), 1L))
  }
  collections <- list(Hallmark_mouse = read_gmt(hallmark_gmt), ImmPort_mouse = readRDS(immport_rds))
  v2_save_rds(collections, file.path(output_root, "manifests", "frozen_pathways.rds"), compress = "gzip")
  manifest <- do.call(rbind, lapply(names(collections), function(collection) data.frame(
    collection, source_path = c(Hallmark_mouse = hallmark_gmt, ImmPort_mouse = immport_rds)[collection],
    source_md5 = v2_md5(c(Hallmark_mouse = hallmark_gmt, ImmPort_mouse = immport_rds)[collection]),
    n_pathways = length(collections[[collection]]),
    min_size = min(lengths(collections[[collection]])), max_size = max(lengths(collections[[collection]])))))
  v2_write_tsv(manifest, file.path(output_root, "manifests", "pathway_manifest.tsv")); collections
}

v2_run_study_analysis <- function(study_id, pseudobulk_root, program_root, gene_root,
                                  gsea_root, registry, pathways, force = FALSE) {
  gene_sets <- attr(registry, "gene_sets")
  for (level in c("target_subtype", "major")) {
    bundle <- readRDS(file.path(pseudobulk_root, "per_study", study_id, paste0("pseudobulk_", level, ".rds")))
    audit <- v2_read_tsv(file.path(pseudobulk_root, "per_study", study_id, "threshold_audit.tsv"))
    for (threshold in V2_THRESHOLDS) for (celltype in names(bundle$counts)) {
      row <- audit[audit$analysis_level == level & audit$cell_type == celltype & audit$threshold == threshold, , drop = FALSE]
      status <- row$status[1]; key <- paste(level, celltype, threshold, sep = "__")
      if (status == "STOP") next
      subset <- v2_subset_bundle(bundle, celltype, threshold)
      for (method in c("edgeR", "DESeq2")) {
        checkpoint <- file.path(gene_root, "per_study", study_id, level,
          paste0(v2_slug(celltype), "_t", threshold, "_", tolower(method), ".rds"))
        if (!file.exists(checkpoint) || force) {
          fit <- if (method == "edgeR") scFactorial:::.scf_fit_edger(subset$counts, subset$metadata, 10L, FALSE) else
            scFactorial:::.scf_fit_deseq2(subset$counts, subset$metadata, 10L, 0.05, FALSE)
          table <- v2_gene_table(fit, subset$metadata, method, study_id, level, celltype, threshold, status, subset$cc)
          v2_save_rds(list(fit = fit, table = table), checkpoint, compress = FALSE)
          v2_write_tsv(table, sub("\\.rds$", ".tsv", checkpoint))
        } else table <- readRDS(checkpoint)$table
        if (threshold == 50L && status == "PASS") for (collection in names(pathways)) {
          gsea <- v2_run_fgsea(table, pathways[[collection]], method)
          gsea <- cbind(data.frame(study_id, analysis_level = level, cell_type = celltype,
            threshold, method, collection, model_status = status, stringsAsFactors = FALSE), gsea)
          v2_write_tsv(gsea, file.path(gsea_root, "per_study", study_id, level,
            paste0(v2_slug(celltype), "_t", threshold, "_", tolower(method), "_", v2_slug(collection), ".tsv")))
        }
      }
      applicable <- registry$program_id[vapply(registry$source_celltype,
        function(source) celltype %in% v2_program_targets(source, level, names(bundle$counts)), logical(1))]
      if (!length(applicable)) next
      mapping <- setNames(lapply(registry$program_id, function(id) if (id %in% applicable) celltype else character()), registry$program_id)
      for (method in c("GSVA", "ssGSEA")) {
        checkpoint <- file.path(program_root, "per_study", study_id, level,
          paste0(v2_slug(celltype), "_t", threshold, "_", tolower(method), ".rds"))
        if (file.exists(checkpoint) && !force) next
        score <- scFactorial::score_programs(setNames(list(subset$counts), celltype), gene_sets,
          sample_data = setNames(list(subset$metadata), celltype), input_type = "counts",
          program_celltypes = mapping, method = method, min_genes = 5L, min_coverage = 0.5,
          verbose = FALSE)
        interaction <- scFactorial::fit_program_interaction(score, inference_scale = "z", verbose = FALSE)
        table <- scFactorial::get_program_effects(interaction)
        table <- cbind(data.frame(study_id, analysis_level = level, cell_type = celltype,
          threshold, model_status = status, stringsAsFactors = FALSE), table)
        scores <- as.data.frame(score)
        scores <- cbind(data.frame(study_id, analysis_level = level, threshold, stringsAsFactors = FALSE), scores)
        v2_save_rds(list(score = score, interaction = interaction, table = table), checkpoint, compress = FALSE)
        v2_write_tsv(table, sub("\\.rds$", "_effects.tsv", checkpoint))
        v2_write_tsv(scores, sub("\\.rds$", "_scores.tsv", checkpoint))
        v2_write_tsv(score$coverage, sub("\\.rds$", "_coverage.tsv", checkpoint))
      }
    }
    rm(bundle); gc(FALSE)
  }
}

v2_bind_files <- function(files) {
  files <- files[file.exists(files)]
  if (!length(files)) return(data.frame())
  dplyr::bind_rows(lapply(files, v2_read_tsv))
}

v2_concordance <- function(edge, deseq) {
  keys <- c("study_id", "analysis_level", "cell_type", "threshold", "gene")
  common <- merge(edge[c(keys, "log2_fold_change", "fdr")], deseq[c(keys, "log2_fold_change", "fdr")],
    by = keys, suffixes = c("_edger", "_deseq2"))
  strata <- interaction(common$study_id, common$analysis_level, common$cell_type, common$threshold, drop = TRUE)
  dplyr::bind_rows(lapply(split(common, strata), function(d) data.frame(
    study_id = d$study_id[1], analysis_level = d$analysis_level[1], cell_type = d$cell_type[1],
    threshold = d$threshold[1], n_common_genes = nrow(d),
    effect_correlation = stats::cor(d$log2_fold_change_edger, d$log2_fold_change_deseq2, use = "pairwise.complete.obs"),
    direction_agreement = mean(sign(d$log2_fold_change_edger) == sign(d$log2_fold_change_deseq2), na.rm = TRUE),
    significance_agreement = mean((d$fdr_edger < .05) == (d$fdr_deseq2 < .05), na.rm = TRUE))))
}

v2_meta_table <- function(data, keys, effect = "effect", se = "standard_error", min_studies = 3L) {
  groups <- interaction(data[keys], drop = TRUE, lex.order = TRUE); output <- list(); loo <- list()
  for (name in levels(groups)) {
    d <- data[groups == name & is.finite(data[[effect]]) & is.finite(data[[se]]) & data[[se]] > 0, , drop = FALSE]
    if (length(unique(d$study_id)) < min_studies) next
    fit <- tryCatch(metafor::rma.uni(yi = d[[effect]], sei = d[[se]], method = "REML", test = "knha"), error = identity)
    if (inherits(fit, "error")) next
    prediction <- predict(fit)
    row <- d[1, keys, drop = FALSE]
    output[[name]] <- cbind(row, data.frame(effect = as.numeric(fit$b), standard_error = fit$se,
      ci_lower = fit$ci.lb, ci_upper = fit$ci.ub, prediction_lower = prediction$pi.lb,
      prediction_upper = prediction$pi.ub, p_value = fit$pval, tau2 = fit$tau2, i2 = fit$I2,
      q = fit$QE, q_p_value = fit$QEp, n_studies = fit$k,
      direction_consistency = max(mean(d[[effect]] > 0), mean(d[[effect]] < 0)),
      evidence_scope = if (fit$k >= 5) "main_evidence_candidate" else "exploratory_3_to_4_studies"))
    if (fit$k >= 3L) loo[[name]] <- cbind(row[rep(1, fit$k), , drop = FALSE],
      omitted_study = d$study_id, as.data.frame(metafor::leave1out(fit)))
  }
  result <- dplyr::bind_rows(output)
  if (nrow(result)) {
    fdr_group <- interaction(result[setdiff(keys, tail(keys, 1L))], drop = TRUE)
    result$fdr <- ave(result$p_value, fdr_group, FUN = p.adjust, method = "BH")
  }
  list(summary = result, leave_one_out = dplyr::bind_rows(loo))
}

v2_pathway_summary <- function(data) {
  keys <- c("analysis_level", "cell_type", "pathway", "method", "threshold", "collection")
  groups <- interaction(data[keys], drop = TRUE, lex.order = TRUE)
  summary <- dplyr::bind_rows(lapply(split(data, groups), function(d) {
    positive <- sum(d$nes > 0, na.rm = TRUE); negative <- sum(d$nes < 0, na.rm = TRUE)
    data.frame(d[1, keys, drop = FALSE], n_studies = nrow(d), n_positive = positive,
      n_negative = negative, direction_consistency = max(positive, negative) / (positive + negative),
      consensus_direction = if (positive > negative) "Activated" else if (negative > positive) "Suppressed" else "Mixed",
      n_nominal_significant = sum(d$p_value < .05, na.rm = TRUE),
      n_fdr_significant = sum(d$fdr < .05, na.rm = TRUE),
      mean_nes_descriptive = mean(d$nes, na.rm = TRUE),
      inference_scope = "descriptive_only_no_nes_meta")
  }))
  overlaps <- list(); k <- 0L
  for (d in split(data, groups)) if (nrow(d) >= 2L) {
    pairs <- combn(seq_len(nrow(d)), 2L)
    for (j in seq_len(ncol(pairs))) {
      a <- pairs[1,j]; b <- pairs[2,j]
      ga <- unique(strsplit(d$leading_edge[a], ";", fixed = TRUE)[[1]])
      gb <- unique(strsplit(d$leading_edge[b], ";", fixed = TRUE)[[1]])
      shared <- intersect(ga, gb); k <- k + 1L
      overlaps[[k]] <- data.frame(d[1, keys, drop = FALSE], study_a = d$study_id[a], study_b = d$study_id[b],
        n_shared = length(shared), jaccard = length(shared) / length(union(ga, gb)),
        overlap_coefficient = length(shared) / min(length(ga), length(gb)),
        shared_genes = paste(shared, collapse = ";"))
    }
  }
  list(summary = summary, overlaps = dplyr::bind_rows(overlaps))
}
