#!/usr/bin/env Rscript

# Audit the frozen native ImmGen labels before any v3 model fitting.
# This script is intentionally read-only with respect to Seurat inputs and
# writes only versioned audit tables under native_labels_v3_20261016.

options(stringsAsFactors = FALSE)

project_root <- Sys.getenv(
  "SCFACTORIAL_PROJECT_FILES",
  "/home/gaojs/0_from_s1/1_Project/2_scFactorial_project_files"
)
design_path <- file.path(
  project_root, "02_reference_inputs", "study_design", "study_design.tsv"
)
output_root <- Sys.getenv(
  "SCFACTORIAL_NATIVE_AUDIT_OUTPUT",
  file.path(project_root, "results", "native_labels_v3_20261016")
)
all_studies <- c(
  "GSE167192", "GSE217160", "GSE180296", "GSE264426",
  "GSE295974", "GSE207029", "GSE300712"
)
study_env <- Sys.getenv("SCFACTORIAL_STUDIES", "")
studies <- if (nzchar(study_env)) trimws(strsplit(study_env, ",", fixed = TRUE)[[1L]]) else all_studies
unknown_studies <- setdiff(studies, all_studies)
if (length(unknown_studies)) stop("Unknown study IDs: ", paste(unknown_studies, collapse = ", "))
thresholds <- c(20L, 50L, 100L)

dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
for (subdir in c("label_inventory", "cell_counts", "design_audit", "manifests")) {
  dir.create(file.path(output_root, subdir), recursive = TRUE, showWarnings = FALSE)
}

write_tsv <- function(x, path) {
  utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

design <- utils::read.delim(design_path, check.names = FALSE, stringsAsFactors = FALSE,
  na.strings = c("", "NA"), quote = "")
required_design <- c("study_id", "sample_id", "group", "factor_A", "factor_B", "data_path")
missing_design <- setdiff(required_design, names(design))
if (length(missing_design)) stop("Study design is missing: ", paste(missing_design, collapse = ", "))

all_inventory <- list()
all_counts <- list()
all_audit <- list()

for (study in studies) {
  sd <- design[design$study_id == study, , drop = FALSE]
  if (!nrow(sd)) stop("No study design rows for ", study)
  input_paths <- unique(sd$data_path)
  if (length(input_paths) != 1L || !file.exists(input_paths)) {
    stop("Invalid or missing Seurat input for ", study, ": ", paste(input_paths, collapse = ", "))
  }
  message("[", study, "] reading ", input_paths)
  seu <- readRDS(input_paths)
  md <- if (inherits(seu, "Seurat")) seu[[]] else if (is.data.frame(seu)) seu else stop("Unsupported object for ", study)
  required_labels <- c("sample", "ImmGenData_labels_major", "ImmGenData_labels_minor")
  missing_labels <- setdiff(required_labels, names(md))
  if (length(missing_labels)) stop(study, " missing metadata column(s): ", paste(missing_labels, collapse = ", "))
  if (anyNA(md$sample) || any(!nzchar(as.character(md$sample)))) stop(study, " has missing sample IDs")
  labels <- data.frame(
    study_id = rep(study, nrow(md)),
    sample_id = as.character(md$sample),
    label_major = as.character(md$ImmGenData_labels_major),
    label_minor = as.character(md$ImmGenData_labels_minor),
    stringsAsFactors = FALSE
  )
  if (anyNA(labels$label_major) || anyNA(labels$label_minor) ||
      any(!nzchar(labels$label_major)) || any(!nzchar(labels$label_minor))) {
    stop(study, " has missing native major/minor labels")
  }
  inventory <- aggregate(sample_id ~ study_id + label_major + label_minor, labels, length)
  names(inventory)[names(inventory) == "sample_id"] <- "n_cells"
  sample_counts <- aggregate(sample_id ~ study_id + label_major + label_minor,
    labels, function(x) length(unique(x)))
  names(sample_counts)[names(sample_counts) == "sample_id"] <- "n_samples"
  inventory$n_samples <- sample_counts$n_samples[match(
    paste(inventory$study_id, inventory$label_major, inventory$label_minor),
    paste(sample_counts$study_id, sample_counts$label_major, sample_counts$label_minor)
  )]
  write_tsv(inventory, file.path(output_root, "label_inventory", paste0(study, "_native_labels.tsv")))
  all_inventory[[study]] <- inventory

  counts <- as.data.frame(table(
    study_id = rep(study, nrow(labels)),
    sample_id = labels$sample_id,
    group = sd$group[match(labels$sample_id, sd$sample_id)],
    label_major = labels$label_major,
    label_minor = labels$label_minor
  ))
  names(counts)[names(counts) == "Freq"] <- "n_cells"
  counts <- counts[counts$n_cells > 0L, , drop = FALSE]
  counts$study_id <- as.character(counts$study_id)
  counts$n_cells <- as.integer(counts$n_cells)
  write_tsv(counts, file.path(output_root, "cell_counts", paste0(study, "_sample_label_counts.tsv")))
  all_counts[[study]] <- counts

  audit_rows <- list(); audit_i <- 0L
  for (analysis_level in c("major", "minor")) {
    label_col <- if (analysis_level == "major") "label_major" else "label_minor"
    for (label in unique(counts[[label_col]])) for (threshold in thresholds) {
      x <- counts[counts[[label_col]] == label, , drop = FALSE]
      retained <- x[x$n_cells >= threshold, , drop = FALSE]
      n_by_group <- table(factor(retained$group,
        levels = c("Control", "ICB", "Partner", "Combination")))
      status <- if (any(n_by_group < 2L)) "STOP" else if (any(n_by_group < 3L)) "EXPLORATORY" else "PASS"
      audit_i <- audit_i + 1L
      audit_rows[[audit_i]] <- data.frame(study_id = study,
        analysis_level = analysis_level, label = label, threshold = threshold,
        n_control = unname(n_by_group[["Control"]]), n_icb = unname(n_by_group[["ICB"]]),
        n_partner = unname(n_by_group[["Partner"]]), n_combination = unname(n_by_group[["Combination"]]),
        status = status, stringsAsFactors = FALSE)
    }
  }
  audit <- do.call(rbind, audit_rows)
  write_tsv(audit, file.path(output_root, "design_audit", paste0(study, "_native_threshold_audit.tsv")))
  all_audit[[study]] <- audit
  rm(seu, md, labels, counts, inventory, audit); gc(FALSE)
}

write_tsv(do.call(rbind, all_inventory), file.path(output_root, "label_inventory", "seven_studies_native_labels.tsv"))
write_tsv(do.call(rbind, all_counts), file.path(output_root, "cell_counts", "seven_studies_sample_label_counts.tsv"))
write_tsv(do.call(rbind, all_audit), file.path(output_root, "design_audit", "seven_studies_native_threshold_audit.tsv"))

manifest <- data.frame(
  scope = "native_ImmGen_major_minor_audit",
  studies = paste(studies, collapse = ","),
  thresholds = paste(thresholds, collapse = ","),
  design_source = normalizePath(design_path, mustWork = TRUE),
  completed_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
  stringsAsFactors = FALSE
)
write_tsv(manifest, file.path(output_root, "manifests", "audit_manifest.tsv"))
utils::capture.output(sessionInfo(), file = file.path(output_root, "manifests", "sessionInfo.txt"))
message("Native label audit written to ", normalizePath(output_root, mustWork = FALSE))
