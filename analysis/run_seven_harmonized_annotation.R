#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)
source("analysis/harmonized_annotation.R")

study_design_path <- Sys.getenv("SCFACTORIAL_STUDY_DESIGN", "../2_scFactorial_project_files/study_design.tsv")
output_root <- Sys.getenv("SCFACTORIAL_HARMONIZED_OUTPUT", "results/harmonized_annotation_v1")
abundance_root <- Sys.getenv("SCFACTORIAL_ABUNDANCE_OUTPUT", "results/abundance_interaction_v1")
resume <- !tolower(Sys.getenv("SCFACTORIAL_RESUME", "true")) %in% c("false", "0", "no")
run_order <- c("GSE167192", "GSE217160", "GSE180296", "GSE264426",
               "GSE295974", "GSE207029", "GSE300712")
requested_studies <- Sys.getenv("SCFACTORIAL_STUDIES", "")
if (nzchar(requested_studies)) {
  requested_studies <- trimws(strsplit(requested_studies, ",", fixed = TRUE)[[1L]])
  unknown <- setdiff(requested_studies, run_order)
  if (length(unknown)) stop("Unknown SCFACTORIAL_STUDIES: ", paste(unknown, collapse = ", "))
  run_order <- run_order[run_order %in% requested_studies]
}

needed <- c("SeuratObject", "Matrix", "speckle", "limma", "scFactorial")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing required packages: ", paste(missing, collapse = ", "))

design <- read_annotation_tsv(study_design_path)
if (!all(run_order %in% unique(design$study_id))) stop("Study design does not contain all requested studies.")
dictionary <- read_annotation_tsv("config/annotation/immgen_rule_dictionary.tsv")
markers <- read_annotation_tsv("config/annotation/dc_marker_panels.tsv")
dirs <- c("mapping", "per_study_metadata", "dc_marker_evidence", "audits", "plots", "manifests")
invisible(lapply(file.path(output_root, dirs), dir.create, recursive = TRUE, showWarnings = FALSE))
invisible(lapply(file.path(abundance_root, c("per_study", "combined_tables", "sensitivity", "diagnostics", "plots", "logs", "manifests")),
  dir.create, recursive = TRUE, showWarnings = FALSE))

infer_condition <- function(x) {
  out <- rep(NA_character_, length(x)); x <- as.character(x)
  out[grepl("^(control|ctrl)", x, ignore.case = TRUE)] <- "Control"
  out[grepl("^ICB", x, ignore.case = TRUE)] <- "ICB"
  out[grepl("^(drug|partner)", x, ignore.case = TRUE)] <- "Partner"
  out[grepl("^(comb|combo|combination)", x, ignore.case = TRUE)] <- "Combination"
  if (anyNA(out)) stop("Could not infer condition from sample: ", paste(unique(x[is.na(out)]), collapse = ", "))
  out
}

write_tsv <- function(x, path) utils::write.table(x, path, sep = "\t", quote = FALSE,
  row.names = FALSE, na = "NA")

# Pass 1 checkpoints observed label combinations so interrupted runs never
# require already completed large RDS files to be read again.
inventories <- list()
for (study in run_order) {
  checkpoint <- file.path(output_root, "mapping", paste0(study, "_inventory.tsv"))
  if (resume && file.exists(checkpoint)) {
    inventories[[study]] <- read_annotation_tsv(checkpoint)
    next
  }
  path <- unique(design$data_path[design$study_id == study])
  if (length(path) != 1L || !file.exists(path)) stop("Invalid RDS path for ", study)
  message("[", study, "] inventory: reading ", path)
  seu <- readRDS(path)
  inventories[[study]] <- inventory_immgen_labels(seu[[]], study)
  write_tsv(inventories[[study]], checkpoint)
  rm(seu); gc(FALSE)
}
inventory <- do.call(rbind, inventories); rownames(inventory) <- NULL
combo_key <- paste(inventory$celltype_major_original, inventory$celltype_fine_original, sep = "\r")
combo_inventory <- aggregate(n_cells ~ celltype_major_original + celltype_fine_original,
  inventory, sum)
combo_inventory$study_id <- "seven_study_inventory"
combo_inventory$n_studies <- vapply(
  paste(combo_inventory$celltype_major_original, combo_inventory$celltype_fine_original, sep = "\r"),
  function(key) length(unique(inventory$study_id[combo_key == key])), integer(1))
mapping <- resolve_immgen_inventory(combo_inventory, dictionary)
write_tsv(mapping, file.path(output_root, "mapping", "immgen_observed_mapping.tsv"))

all_availability <- list(); all_conflicts <- list(); all_effects <- list(); all_sensitivity <- list()
for (study in run_order) {
  sidecar_path <- file.path(output_root, "per_study_metadata", paste0(study, "_harmonized_metadata.rds"))
  evidence_path <- file.path(output_root, "dc_marker_evidence", paste0(study, "_dc_evidence.tsv"))
  availability_path <- file.path(output_root, "audits", paste0(study, "_subtype_availability.tsv"))
  path <- unique(design$data_path[design$study_id == study])
  message("[", study, "] harmonisation: reading ", path)
  seu <- readRDS(path); md <- seu[[]]
  sample_values <- as.character(md$sample)
  condition <- infer_condition(sample_values)
  study_mapping <- mapping
  fake_evidence <- data.frame(candidate_subtype = TARGET_DC_SUBTYPES, marker_status = "PASS")
  candidate <- apply_harmonized_annotation(md, study_mapping, study, fake_evidence)
  candidate$sample <- sample_values
  dc_evidence <- evaluate_dc_marker_evidence(seu, candidate, study, "sample", markers)
  write_tsv(dc_evidence, evidence_path)
  sidecar <- apply_harmonized_annotation(md, study_mapping, study, dc_evidence)
  if (!identical(sidecar$cell_barcode, colnames(seu)) || nrow(sidecar) != ncol(seu)) stop("Barcode conservation failed for ", study)
  saveRDS(sidecar, sidecar_path, compress = "gzip")
  conflict <- audit_annotation_conflicts(sidecar); conflict$study_id <- study
  write_tsv(conflict, file.path(output_root, "audits", paste0(study, "_annotation_conflicts.tsv")))
  all_conflicts[[study]] <- conflict

  sd <- design[design$study_id == study, , drop = FALSE]
  sample_data <- data.frame(sample = sd$sample_id, condition = sd$group,
    ConditionA = as.logical(sd$factor_A), ConditionB = as.logical(sd$factor_B),
    subject_id = sd$subject_id, independence_status = sd$independence_status,
    study_id = study, stringsAsFactors = FALSE)
  scope <- if (unique(sd$sequenced_fraction) == "CD45+ cells") "sequenced_immune_compartment" else "all_captured_tumor_cells"
  sample_data$denominator_scope <- scope
  sample_data$analysis_level <- "target_subtype"
  audit_md <- transform(sidecar, sample = sample_values)
  availability <- rbind(
    audit_subtype_availability(audit_md, sample_data, study,
      label_col = "celltype_major_harmonized", analysis_level = "major",
      label_levels = sort(unique(sidecar$celltype_major_harmonized)),
      denominator_scope = scope),
    audit_subtype_availability(audit_md, sample_data, study,
      label_col = "celltype_subtype_harmonized", analysis_level = "target_subtype",
      label_levels = unique(c("CD4 T", "CD8 T", "Treg", "Other T", "Macrophage",
        "cDC1", "cDC2", "pDC", "DC", "NK", "NKT",
        sort(unique(sidecar$celltype_subtype_harmonized)))),
      denominator_scope = scope)
  )
  availability$dc_marker_status <- ifelse(availability$subtype %in% dc_evidence$candidate_subtype,
    dc_evidence$marker_status[match(availability$subtype, dc_evidence$candidate_subtype)], NA_character_)
  failed_dc <- availability$analysis_level == "target_subtype" &
    availability$subtype %in% dc_evidence$candidate_subtype &
    availability$dc_marker_status != "PASS"
  availability$annotation_usable[failed_dc] <- FALSE
  availability$abundance_model_usable[failed_dc] <- FALSE
  availability$stop_reason[failed_dc] <- paste0("DC_marker_gate_failed:",
    dc_evidence$downgrade_reason[match(availability$subtype[failed_dc], dc_evidence$candidate_subtype)])
  design_verified <- all(grepl("confirmed independent|independence confirmed",
    tolower(sample_data$independence_status)))
  if (!design_verified) {
    availability$abundance_model_usable <- FALSE
    availability$stop_reason <- ifelse(is.na(availability$stop_reason) |
      !nzchar(availability$stop_reason), "study_design_not_fully_verified",
      paste(availability$stop_reason, "study_design_not_fully_verified", sep = ";"))
  }
  write_tsv(availability, availability_path); all_availability[[study]] <- availability

  annotations <- list(major = sidecar$celltype_major_harmonized,
                      target_subtype = sidecar$celltype_subtype_harmonized)
  annotation_levels <- list(
    major = sort(unique(sidecar$celltype_major_harmonized)),
    target_subtype = unique(c("CD4 T", "CD8 T", "Treg", "Other T", "Macrophage",
      "cDC1", "cDC2", "pDC", "DC", "NK", "NKT",
      sort(unique(sidecar$celltype_subtype_harmonized)))))
  expected_denominator <- as.numeric(table(factor(sample_values, levels = sample_data$sample)))
  for (level in names(annotations)) {
    count_matrix <- unclass(table(factor(annotations[[level]], levels = annotation_levels[[level]]),
      factor(sample_values, levels = sample_data$sample)))
    if (!identical(as.numeric(colSums(count_matrix)), expected_denominator)) {
      stop("Composition denominator invariant failed for ", study, " / ", level)
    }
    level_data <- sample_data; level_data$analysis_level <- level
    abundance <- scFactorial::fit_abundance_interaction(count_matrix, level_data,
      transform = "asin", subject_col = "subject_id", verbose = FALSE)
    key <- paste(study, level, sep = "__")
    scFactorial::save_scfactorial(abundance,
      file.path(abundance_root, "per_study", paste0(study, "_", level, "_abundance.rds")),
      compress = FALSE)
    write_tsv(abundance$sample_proportions, file.path(abundance_root, "per_study", paste0(study, "_", level, "_sample_proportions.tsv")))
    write_tsv(abundance$effects, file.path(abundance_root, "per_study", paste0(study, "_", level, "_asin_effects.tsv")))
    write_tsv(abundance$sensitivity, file.path(abundance_root, "sensitivity", paste0(study, "_", level, "_logit_effects.tsv")))
    all_effects[[key]] <- abundance$effects; all_sensitivity[[key]] <- abundance$sensitivity
  }
  rm(seu, md, sidecar, candidate, count_matrix, abundance); gc(FALSE)
}

write_tsv(do.call(rbind, all_availability), file.path(output_root, "audits", "study_subtype_availability.tsv"))
write_tsv(do.call(rbind, all_conflicts), file.path(output_root, "audits", "seven_study_annotation_conflicts.tsv"))
write_tsv(do.call(rbind, all_effects), file.path(abundance_root, "combined_tables", "asin_effects.tsv"))
write_tsv(do.call(rbind, all_sensitivity), file.path(abundance_root, "combined_tables", "logit_effects.tsv"))
manifest <- data.frame(annotation_version = ANNOTATION_VERSION,
  speckle_version = as.character(utils::packageVersion("speckle")),
  mapping_md5 = unname(tools::md5sum(file.path(output_root, "mapping", "immgen_observed_mapping.tsv"))),
  completed_at_utc = format(Sys.time(), tz = "UTC", usetz = TRUE))
write_tsv(manifest, file.path(output_root, "manifests", "run_manifest.tsv"))
input_info <- file.info(unique(design$data_path[design$study_id %in% run_order]))
input_manifest <- data.frame(
  study_id = vapply(rownames(input_info), function(path) unique(design$study_id[design$data_path == path]), character(1)),
  input_rds = rownames(input_info), size_bytes = input_info$size,
  modified_at = format(input_info$mtime, tz = "UTC", usetz = TRUE),
  stringsAsFactors = FALSE)
write_tsv(input_manifest, file.path(output_root, "manifests", "input_rds_manifest.tsv"))
package_manifest <- data.frame(package = c("scFactorial", "speckle", "limma", "SeuratObject", "edgeR"),
  version = vapply(c("scFactorial", "speckle", "limma", "SeuratObject", "edgeR"),
    function(pkg) if (requireNamespace(pkg, quietly = TRUE)) as.character(utils::packageVersion(pkg)) else NA_character_, character(1)))
write_tsv(package_manifest, file.path(output_root, "manifests", "session_packages.tsv"))
utils::capture.output(sessionInfo(), file = file.path(output_root, "manifests", "sessionInfo.txt"))
source("analysis/plot_harmonized_results.R")
plot_harmonized_results(output_root, abundance_root)
