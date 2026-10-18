# Conservative ImmGen harmonisation helpers.
# These functions intentionally live outside the package API: they create
# versioned metadata sidecars without modifying source Seurat RDS files.

ANNOTATION_VERSION <- "immgen_harmonized_v1.0.0"
TARGET_DC_SUBTYPES <- c("cDC1", "cDC2", "pDC")

read_annotation_tsv <- function(path) {
  utils::read.delim(path, check.names = FALSE, stringsAsFactors = FALSE,
                    na.strings = c("", "NA"), quote = "")
}

normalize_immgen_major <- function(x) {
  x <- trimws(as.character(x))
  aliases <- c(
    "Macrophages" = "Macrophage", "Macrophage" = "Macrophage",
    "T cell" = "T cells", "T cells" = "T cells",
    "Dendritic cell" = "DC", "Dendritic cells" = "DC", "DC" = "DC",
    "NK cells" = "NK", "NK" = "NK", "NKT cells" = "NKT", "NKT" = "NKT"
  )
  hit <- match(x, names(aliases))
  x[!is.na(hit)] <- unname(aliases[hit[!is.na(hit)]])
  x
}

inventory_immgen_labels <- function(metadata, study_id,
                                    major_col = "ImmGenData_labels_major",
                                    fine_col = "ImmGenData_labels_minor") {
  stopifnot(is.data.frame(metadata), length(study_id) == 1L)
  missing <- setdiff(c(major_col, fine_col), names(metadata))
  if (length(missing)) stop("Missing ImmGen metadata: ", paste(missing, collapse = ", "))
  major <- as.character(metadata[[major_col]])
  fine <- as.character(metadata[[fine_col]])
  if (anyNA(major) || anyNA(fine) || any(!nzchar(major)) || any(!nzchar(fine))) {
    stop("Major and fine ImmGen labels must be complete before harmonisation.")
  }
  key <- paste(major, fine, sep = "\r")
  tab <- table(key)
  parts <- strsplit(names(tab), "\r", fixed = TRUE)
  data.frame(
    study_id = study_id,
    celltype_major_original = vapply(parts, `[`, character(1), 1L),
    celltype_fine_original = vapply(parts, `[`, character(1), 2L),
    n_cells = as.integer(tab), stringsAsFactors = FALSE, check.names = FALSE
  )
}

.rule_matches <- function(rule, major, fine) {
  accepted <- rule$accepted_major
  major_ok <- identical(accepted, "*") || major %in% strsplit(accepted, "|", fixed = TRUE)[[1L]]
  major_ok && grepl(rule$fine_pattern, fine, perl = TRUE, ignore.case = TRUE)
}

resolve_immgen_inventory <- function(inventory, dictionary) {
  required <- c("rule_id", "priority", "fine_pattern", "accepted_major",
                "harmonized_major", "harmonized_subtype", "base_confidence",
                "requires_dc_marker_gate", "mapping_version")
  if (length(setdiff(required, names(dictionary)))) stop("Invalid rule dictionary schema.")
  dictionary <- dictionary[order(as.integer(dictionary$priority)), , drop = FALSE]
  if (anyDuplicated(dictionary$priority)) stop("Rule priorities must be unique.")
  rows <- lapply(seq_len(nrow(inventory)), function(i) {
    major <- inventory$celltype_major_original[i]
    fine <- inventory$celltype_fine_original[i]
    hits <- which(vapply(seq_len(nrow(dictionary)), function(j)
      .rule_matches(dictionary[j, , drop = FALSE], major, fine), logical(1)))
    if (!length(hits)) stop("Unmapped major/fine combination: ", major, " / ", fine)
    rule <- dictionary[hits[1L], , drop = FALSE]
    normalized <- normalize_immgen_major(major)
    hmajor <- if (rule$harmonized_major == "{major_normalized}") normalized else rule$harmonized_major
    subtype <- if (rule$harmonized_subtype == "{major_normalized}") normalized else rule$harmonized_subtype
    resolved <- data.frame(inventory[i, , drop = FALSE],
      rule_id = rule$rule_id, celltype_major_harmonized = hmajor,
      celltype_subtype_candidate = subtype,
      base_confidence = rule$base_confidence,
      requires_dc_marker_gate = as.logical(rule$requires_dc_marker_gate),
      mapping_version = rule$mapping_version, stringsAsFactors = FALSE)
    if (!"n_studies" %in% names(resolved)) resolved$n_studies <- 1L
    resolved
  })
  do.call(rbind, rows)
}

validate_immgen_mapping <- function(mapping, inventory) {
  keys <- c("celltype_major_original", "celltype_fine_original")
  if (anyDuplicated(mapping[keys])) stop("Observed mapping contains duplicate keys.")
  expected <- unique(do.call(paste, c(inventory[keys], sep = "\r")))
  observed <- do.call(paste, c(mapping[keys], sep = "\r"))
  absent <- setdiff(expected, observed)
  extra <- setdiff(observed, expected)
  if (length(absent) || length(extra)) {
    stop("Observed mapping is not an exact inventory join (missing=", length(absent),
         ", extra=", length(extra), ").")
  }
  invisible(TRUE)
}

evaluate_dc_marker_evidence <- function(seurat, candidate_annotations, study_id,
                                        sample_col, marker_panels,
                                        assay = SeuratObject::DefaultAssay(seurat),
                                        layer = "data") {
  stopifnot(nrow(candidate_annotations) == ncol(seurat))
  expr <- SeuratObject::LayerData(seurat, assay = assay, layer = layer)
  genes <- rownames(expr)
  subtype_col <- if ("celltype_subtype_candidate" %in% names(candidate_annotations)) {
    "celltype_subtype_candidate"
  } else if ("celltype_subtype_harmonized" %in% names(candidate_annotations)) {
    "celltype_subtype_harmonized"
  } else stop("Candidate annotations lack a subtype column.")
  dc_all <- which(candidate_annotations$celltype_major_harmonized == "DC")
  output <- list()
  for (subtype in TARGET_DC_SUBTYPES) {
    candidate <- which(candidate_annotations[[subtype_col]] == subtype &
                         candidate_annotations$celltype_major_harmonized == "DC")
    panel <- marker_panels[marker_panels$candidate_subtype == subtype, , drop = FALSE]
    panel <- panel[panel$gene %in% genes, , drop = FALSE]
    core <- panel$gene[as.logical(panel$core_marker)]
    other <- setdiff(dc_all, candidate)
    det <- if (length(candidate) && nrow(panel)) as.numeric(Matrix::rowMeans(expr[panel$gene, candidate, drop = FALSE] > 0)) else rep(NA_real_, nrow(panel))
    lfc <- if (length(candidate) && length(other) && nrow(panel)) {
      as.numeric(log2((Matrix::rowMeans(expr[panel$gene, candidate, drop = FALSE]) + 1e-8) /
             (Matrix::rowMeans(expr[panel$gene, other, drop = FALSE]) + 1e-8))
      )
    } else rep(NA_real_, nrow(panel))
    names(det) <- names(lfc) <- panel$gene
    n_samples <- length(unique(candidate_annotations[[sample_col]][candidate]))
    n_detect <- sum(det[intersect(names(det), core)] >= 0.10, na.rm = TRUE)
    n_lfc <- sum(lfc[intersect(names(lfc), core)] >= 0.5, na.rm = TRUE)
    pass <- length(candidate) >= 50L && n_samples >= 2L && n_detect >= 2L && n_lfc >= 2L
    reason <- c(if (length(candidate) < 50L) "candidate_cells<50",
                if (n_samples < 2L) "candidate_samples<2",
                if (n_detect < 2L) "core_markers_detected<2",
                if (n_lfc < 2L) "core_markers_log2FC>=0.5<2")
    output[[subtype]] <- data.frame(
      study_id = study_id, candidate_subtype = subtype,
      candidate_cells = length(candidate), candidate_samples = n_samples,
      core_markers_available = length(core), markers_detection_pass = n_detect,
      markers_log2fc_pass = n_lfc, marker_status = if (pass) "PASS" else "FAIL",
      downgrade_reason = if (pass) NA_character_ else paste(reason, collapse = ";"),
      detection_rates = paste(names(det), signif(det, 3), sep = "=", collapse = ";"),
      log2fc_vs_other_dc = paste(names(lfc), signif(lfc, 3), sep = "=", collapse = ";"),
      stringsAsFactors = FALSE)
  }
  do.call(rbind, output)
}

apply_harmonized_annotation <- function(metadata, mapping, study_id, dc_evidence = NULL,
                                        major_col = "ImmGenData_labels_major",
                                        fine_col = "ImmGenData_labels_minor") {
  inventory <- inventory_immgen_labels(metadata, study_id, major_col, fine_col)
  validate_immgen_mapping(mapping, inventory)
  key <- paste(metadata[[major_col]], metadata[[fine_col]], sep = "\r")
  map_key <- paste(mapping$celltype_major_original,
                   mapping$celltype_fine_original, sep = "\r")
  idx <- match(key, map_key)
  if (anyNA(idx)) stop("Exact observed mapping join failed.")
  out <- data.frame(
    cell_barcode = rownames(metadata),
    celltype_major_original = as.character(metadata[[major_col]]),
    celltype_fine_original = as.character(metadata[[fine_col]]),
    celltype_major_harmonized = mapping$celltype_major_harmonized[idx],
    celltype_subtype_harmonized = mapping$celltype_subtype_candidate[idx],
    annotation_rule_id = mapping$rule_id[idx],
    annotation_confidence = mapping$base_confidence[idx],
    major_fine_concordant = TRUE,
    annotation_fallback_reason = NA_character_,
    annotation_version = ANNOTATION_VERSION,
    stringsAsFactors = FALSE)
  original_major <- normalize_immgen_major(out$celltype_major_original)
  out$major_fine_concordant <- original_major == out$celltype_major_harmonized
  t_specific <- out$celltype_subtype_harmonized %in% c("CD4 T", "CD8 T", "Treg")
  discordant_t <- t_specific & !out$major_fine_concordant
  out$annotation_confidence[discordant_t] <- "Moderate"
  out$annotation_fallback_reason[discordant_t] <- "explicit_T_fine_overrode_discordant_major"
  other_override <- !t_specific & !out$major_fine_concordant &
    out$annotation_confidence == "High"
  out$annotation_confidence[other_override] <- "Fallback"
  out$annotation_fallback_reason[other_override] <- "fine_overrode_discordant_major"
  macrophage_dc_conflict <- original_major == "Macrophage" &
    out$celltype_subtype_harmonized %in% TARGET_DC_SUBTYPES
  out$celltype_major_harmonized[macrophage_dc_conflict] <- "Macrophage"
  out$celltype_subtype_harmonized[macrophage_dc_conflict] <- "Macrophage"
  out$annotation_confidence[macrophage_dc_conflict] <- "Fallback"
  out$major_fine_concordant[macrophage_dc_conflict] <- FALSE
  out$annotation_fallback_reason[macrophage_dc_conflict] <- "DC_fine_with_macrophage_major"
  if (any(out$celltype_subtype_harmonized %in% TARGET_DC_SUBTYPES)) {
    if (is.null(dc_evidence)) stop("DC candidates require study-level marker evidence.")
    status <- setNames(dc_evidence$marker_status, dc_evidence$candidate_subtype)
    failed <- out$celltype_subtype_harmonized %in% names(status)[status != "PASS"]
    out$annotation_fallback_reason[failed] <- "DC_marker_gate_failed"
    out$celltype_subtype_harmonized[failed] <- "DC"
    out$annotation_confidence[failed] <- "Fallback"
  }
  if (any(grepl("(^|[ _-])M[12]($|[ _-])", out$celltype_subtype_harmonized, perl = TRUE))) {
    stop("Forbidden M1/M2 subtype survived harmonisation.")
  }
  if (anyDuplicated(out$cell_barcode) || !identical(out$cell_barcode, rownames(metadata))) {
    stop("Barcode uniqueness/order invariant failed.")
  }
  out
}

audit_annotation_conflicts <- function(metadata) {
  stopifnot(all(c("celltype_major_original", "celltype_fine_original",
                  "celltype_major_harmonized", "celltype_subtype_harmonized",
                  "major_fine_concordant") %in% names(metadata)))
  aggregate(list(n_cells = rep.int(1L, nrow(metadata))),
    metadata[c("celltype_major_original", "celltype_fine_original",
               "celltype_major_harmonized", "celltype_subtype_harmonized",
               "major_fine_concordant")], sum)
}

audit_subtype_availability <- function(metadata, sample_data, study_id,
                                       sample_col = "sample",
                                       condition_col = "condition",
                                       label_col = "celltype_subtype_harmonized",
                                       analysis_level = "target_subtype",
                                       label_levels = NULL,
                                       denominator_scope = NA_character_) {
  conditions <- c("Control", "ICB", "Partner", "Combination")
  stopifnot(all(c(sample_col, label_col) %in% names(metadata)))
  sample_data <- sample_data[match(unique(metadata[[sample_col]]), sample_data$sample), , drop = FALSE]
  if (anyNA(sample_data$sample)) stop("Sample metadata is incomplete.")
  if (is.null(label_levels)) label_levels <- sort(unique(metadata[[label_col]]))
  cells <- table(factor(metadata[[label_col]], levels = label_levels),
                 factor(metadata[[sample_col]], levels = sample_data$sample))
  result <- lapply(rownames(cells), function(ct) {
    counts <- as.integer(cells[ct, ])
    group <- as.character(sample_data[[condition_col]])
    by_group <- function(fun) setNames(vapply(conditions, function(g) fun(counts[group == g]), numeric(1)), conditions)
    total <- sum(counts); samples <- by_group(function(z) length(z)); nonzero <- by_group(function(z) sum(z > 0))
    selected <- metadata[[label_col]] == ct
    row <- data.frame(study_id = study_id, analysis_level = analysis_level, subtype = ct,
      total_cells = total, denominator_scope = denominator_scope,
      conflict_fraction = if (any(selected)) mean(!metadata$major_fine_concordant[selected]) else NA_real_,
      confidence_high = sum(metadata$annotation_confidence[selected] == "High"),
      confidence_moderate = sum(metadata$annotation_confidence[selected] == "Moderate"),
      confidence_fallback = sum(metadata$annotation_confidence[selected] == "Fallback"),
      stringsAsFactors = FALSE)
    for (g in conditions) {
      tag <- tolower(g)
      row[[paste0(tag, "_cells")]] <- sum(counts[group == g])
      row[[paste0(tag, "_samples")]] <- samples[g]
      row[[paste0(tag, "_nonzero_samples")]] <- nonzero[g]
      for (threshold in c(20L, 50L, 100L)) row[[paste0(tag, "_samples_ge", threshold)]] <- sum(counts[group == g] >= threshold)
    }
    usable <- total >= 50L && all(samples >= 3L) && all(nonzero >= 2L)
    row$annotation_usable <- TRUE
    row$abundance_model_usable <- usable
    row$stop_reason <- if (usable) NA_character_ else paste(c(if (total < 50L) "total_cells<50", if (any(samples < 3L)) "samples_per_group<3", if (any(nonzero < 2L)) "nonzero_samples_per_group<2"), collapse = ";")
    row
  })
  do.call(rbind, result)
}
