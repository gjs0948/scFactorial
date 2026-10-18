#!/usr/bin/env Rscript

plot_harmonized_results <- function(
    annotation_root = "results/harmonized_annotation_v1",
    abundance_root = "results/abundance_interaction_v1") {
  read_tsv <- function(path) utils::read.delim(path, check.names = FALSE,
    stringsAsFactors = FALSE, na.strings = "NA")
  ann_plot_dir <- file.path(annotation_root, "plots")
  abundance_plot_dir <- file.path(abundance_root, "plots")
  dir.create(ann_plot_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(abundance_plot_dir, recursive = TRUE, showWarnings = FALSE)

  conflicts <- read_tsv(file.path(annotation_root, "audits", "seven_study_annotation_conflicts.tsv"))
  flow <- stats::xtabs(n_cells ~ celltype_major_original + celltype_subtype_harmonized,
                       conflicts)
  keep_rows <- order(rowSums(flow), decreasing = TRUE)[seq_len(min(25L, nrow(flow)))]
  keep_cols <- order(colSums(flow), decreasing = TRUE)[seq_len(min(25L, ncol(flow)))]
  grDevices::pdf(file.path(ann_plot_dir, "annotation_flow_heatmap.pdf"), width = 11, height = 9)
  graphics::par(mar = c(10, 11, 3, 2))
  graphics::image(seq_len(length(keep_cols)), seq_len(length(keep_rows)),
    t(log1p(flow[keep_rows, keep_cols, drop = FALSE])), axes = FALSE,
    xlab = "Harmonized leaf", ylab = "Original major",
    main = "ImmGen annotation flow (log1p cell count)")
  graphics::axis(1, seq_along(keep_cols), colnames(flow)[keep_cols], las = 2, cex.axis = 0.65)
  graphics::axis(2, seq_along(keep_rows), rownames(flow)[keep_rows], las = 2, cex.axis = 0.65)
  grDevices::dev.off()

  evidence_files <- list.files(file.path(annotation_root, "dc_marker_evidence"),
    pattern = "_dc_evidence.tsv$", full.names = TRUE)
  evidence <- do.call(rbind, lapply(evidence_files, read_tsv))
  grDevices::pdf(file.path(ann_plot_dir, "dc_marker_evidence.pdf"), width = 9, height = 6)
  x <- seq_len(nrow(evidence)); pass <- evidence$marker_status == "PASS"
  graphics::plot(x, evidence$markers_detection_pass, ylim = c(00, 3.2), pch = 21,
    bg = ifelse(pass, "#238b45", "#cb181d"), xaxt = "n",
    xlab = "Study / candidate subtype", ylab = "Core markers passing threshold",
    main = "Study-level DC marker gate")
  graphics::points(x, evidence$markers_log2fc_pass, pch = 24,
    bg = ifelse(pass, "#74c476", "#fb6a4a"))
  graphics::abline(h = 2, lty = 2)
  graphics::axis(1, x, paste(evidence$study_id, evidence$candidate_subtype, sep = "\n"),
                 las = 2, cex.axis = 0.55)
  graphics::legend("topright", c("Detection", "log2FC"), pch = c(21, 24), pt.bg = "grey70")
  grDevices::dev.off()

  proportion_files <- list.files(file.path(abundance_root, "per_study"),
    pattern = "_target_subtype_sample_proportions.tsv$", full.names = TRUE)
  props <- do.call(rbind, lapply(proportion_files, read_tsv))
  targets <- c("CD4 T", "CD8 T", "Treg", "Other T", "Macrophage",
               "cDC1", "cDC2", "pDC", "DC", "NK", "NKT")
  props <- props[props$cell_type %in% targets, , drop = FALSE]
  grDevices::pdf(file.path(abundance_plot_dir, "sample_proportions_by_condition.pdf"),
                 width = 12, height = 8, onefile = TRUE)
  for (study in unique(props$study_id)) {
    z <- props[props$study_id == study, , drop = FALSE]
    graphics::boxplot(raw_proportion ~ interaction(cell_type, condition, drop = TRUE), z,
      las = 2, cex.axis = 0.45, outline = FALSE, ylab = "Raw sample proportion",
      main = paste(study, "target-subtype composition"))
    graphics::stripchart(raw_proportion ~ interaction(cell_type, condition, drop = TRUE), z,
      vertical = TRUE, method = "jitter", pch = 16, cex = 0.45, col = "#08519c80", add = TRUE)
  }
  grDevices::dev.off()

  asin <- read_tsv(file.path(abundance_root, "combined_tables", "asin_effects.tsv"))
  logit <- read_tsv(file.path(abundance_root, "combined_tables", "logit_effects.tsv"))
  grDevices::pdf(file.path(abundance_plot_dir, "interaction_effect_forest.pdf"), width = 9, height = 5)
  inferential <- asin[is.finite(asin$interaction_effect), , drop = FALSE]
  if (!nrow(inferential)) {
    graphics::plot.new(); graphics::text(0.5, 0.55, "No inferential estimates", cex = 1.3)
    graphics::text(0.5, 0.45, "Study independence is not yet confirmed; all models STOP")
  } else {
    inferential <- inferential[order(inferential$interaction_effect), , drop = FALSE]
    graphics::plot(inferential$interaction_effect, seq_len(nrow(inferential)),
      xlim = range(c(inferential$CI95_low, inferential$CI95_high), na.rm = TRUE),
      yaxt = "n", ylab = "", xlab = "Arcsin-scale interaction effect", pch = 16)
    graphics::segments(inferential$CI95_low, seq_len(nrow(inferential)),
                       inferential$CI95_high, seq_len(nrow(inferential)))
    graphics::abline(v = 0, lty = 2)
  }
  grDevices::dev.off()

  merged <- merge(asin[c("study_id", "analysis_level", "cell_type", "interaction_effect")],
    logit[c("study_id", "analysis_level", "cell_type", "interaction_effect")],
    by = c("study_id", "analysis_level", "cell_type"), suffixes = c("_asin", "_logit"))
  grDevices::pdf(file.path(abundance_plot_dir, "asin_logit_sensitivity.pdf"), width = 6, height = 6)
  finite <- is.finite(merged$interaction_effect_asin) & is.finite(merged$interaction_effect_logit)
  if (!any(finite)) {
    graphics::plot.new(); graphics::text(0.5, 0.55, "No inferential sensitivity estimates")
    graphics::text(0.5, 0.45, "Descriptive transformed proportions remain in sample tables")
  } else {
    graphics::plot(merged$interaction_effect_asin[finite], merged$interaction_effect_logit[finite],
      xlab = "Arcsin effect", ylab = "Logit effect", pch = 16)
    graphics::abline(h = 0, v = 0, lty = 2)
  }
  grDevices::dev.off()
  invisible(TRUE)
}

if (sys.nframe() == 0L) plot_harmonized_results()
