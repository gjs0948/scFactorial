#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)
package_root <- "/home/gaojs/0_from_s1/1_Project/2_scFactorial"
design_path <- "/home/gaojs/0_from_s1/1_Project/2_scFactorial_project_files/study_design.tsv"
input_root <- file.path(package_root, "results", "abundance_interaction_v1")
output_root <- file.path(package_root, "results", "abundance_interaction_v2_confirmed_design")
annotation_root <- file.path(package_root, "results", "harmonized_annotation_v1")

if (!requireNamespace("devtools", quietly = TRUE)) stop("devtools is required")
devtools::load_all(package_root, quiet = TRUE)
source(file.path(package_root, "analysis", "plot_harmonized_results.R"))

read_tsv <- function(path) utils::read.delim(path, check.names = FALSE,
  stringsAsFactors = FALSE, na.strings = "NA", quote = "")
write_tsv <- function(x, path) utils::write.table(x, path, sep = "\t",
  quote = FALSE, row.names = FALSE, na = "NA")

design <- read_tsv(design_path)
required_design <- c("study_id", "sample_id", "group", "factor_A", "factor_B",
  "subject_id", "independence_status", "batch_status", "shared_control_status",
  "biological_replicate_status", "design_confirmation_source",
  "design_confirmation_date", "sequenced_fraction")
if (length(setdiff(required_design, names(design)))) stop("Design confirmation fields are incomplete")
if (anyNA(design$subject_id) || anyDuplicated(paste(design$study_id, design$subject_id))) {
  stop("Confirmed subject IDs must be unique within study")
}
if (!all(grepl("confirmed independent", tolower(design$independence_status)))) {
  stop("Not every sample is confirmed independent")
}
if (!all(grepl("confirmed none", tolower(design$shared_control_status)))) {
  stop("Shared-control confirmation is incomplete")
}

dirs <- c("per_study", "combined_tables", "sensitivity", "diagnostics",
          "plots", "logs", "manifests")
invisible(lapply(file.path(output_root, dirs), dir.create,
                 recursive = TRUE, showWarnings = FALSE))

studies <- unique(design$study_id)
levels <- c("major", "target_subtype")
all_effects <- all_sensitivity <- all_qc <- list()

for (study in studies) {
  sd <- design[design$study_id == study, , drop = FALSE]
  scope <- if (identical(unique(sd$sequenced_fraction), "CD45+ cells")) {
    "sequenced_immune_compartment"
  } else {
    "all_captured_tumor_cells"
  }
  for (level in levels) {
    source_path <- file.path(input_root, "per_study",
      paste0(study, "_", level, "_sample_proportions.tsv"))
    old <- read_tsv(source_path)
    if (anyDuplicated(old[c("cell_type", "sample")])) stop("Duplicate count rows: ", source_path)
    counts <- unclass(stats::xtabs(cell_count ~ cell_type + sample, old))
    if (!setequal(colnames(counts), sd$sample_id)) stop("Sample mismatch: ", study, " / ", level)
    counts <- counts[, sd$sample_id, drop = FALSE]
    if (any(counts < 0) || any(counts != floor(counts))) stop("Invalid counts: ", source_path)
    old_total <- tapply(old$cell_count, old$sample, sum)
    if (!identical(as.numeric(colSums(counts)), as.numeric(old_total[colnames(counts)]))) {
      stop("Denominator reconstruction failed: ", study, " / ", level)
    }

    sample_data <- data.frame(
      sample = sd$sample_id, condition = sd$group,
      ConditionA = as.logical(sd$factor_A), ConditionB = as.logical(sd$factor_B),
      subject_id = sd$subject_id, independence_status = sd$independence_status,
      shared_control_status = "confirmed_none", study_id = study,
      analysis_level = level, denominator_scope = scope,
      stringsAsFactors = FALSE
    )
    fit <- fit_abundance_interaction(counts, sample_data, transform = "asin",
      subject_col = "subject_id", batch_col = NULL, verbose = FALSE)
    fit$effects$batch_status <- "not_adjusted_confirmed_not_confounded"
    fit$sensitivity$batch_status <- "not_adjusted_confirmed_not_confounded"
    fit$parameters$batch_design_status <- unique(sd$batch_status)
    fit$parameters$design_confirmation_source <- unique(sd$design_confirmation_source)
    fit$parameters$design_confirmation_date <- unique(sd$design_confirmation_date)
    scFactorial:::.scf_validate_result(fit)

    key <- paste(study, level, sep = "__")
    save_scfactorial(fit, file.path(output_root, "per_study",
      paste0(study, "_", level, "_abundance.rds")), compress = FALSE)
    write_tsv(fit$sample_proportions, file.path(output_root, "per_study",
      paste0(study, "_", level, "_sample_proportions.tsv")))
    write_tsv(fit$effects, file.path(output_root, "per_study",
      paste0(study, "_", level, "_asin_effects.tsv")))
    write_tsv(fit$sensitivity, file.path(output_root, "sensitivity",
      paste0(study, "_", level, "_logit_effects.tsv")))
    qc <- fit$celltype_qc; qc$study_id <- study; qc$analysis_level <- level
    all_effects[[key]] <- fit$effects
    all_sensitivity[[key]] <- fit$sensitivity
    all_qc[[key]] <- qc
  }
}

effects <- do.call(rbind, all_effects); rownames(effects) <- NULL
sensitivity <- do.call(rbind, all_sensitivity); rownames(sensitivity) <- NULL
qc <- do.call(rbind, all_qc); rownames(qc) <- NULL
write_tsv(effects, file.path(output_root, "combined_tables", "asin_effects.tsv"))
write_tsv(sensitivity, file.path(output_root, "combined_tables", "logit_effects.tsv"))
write_tsv(qc, file.path(output_root, "diagnostics", "celltype_qc.tsv"))

confirmation <- unique(design[c("study_id", "independence_status", "batch_status",
  "shared_control_status", "biological_replicate_status",
  "design_confirmation_source", "design_confirmation_date")])
write_tsv(confirmation, file.path(output_root, "manifests", "design_confirmation.tsv"))
manifest <- data.frame(
  run_version = "abundance_interaction_v2_confirmed_design",
  source_counts = "abundance_interaction_v1 validated sample count tables",
  primary_transform = "asin", sensitivity_transform = "logit",
  batch_adjustment = "none; confirmed not condition-confounded; IDs unavailable",
  completed_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
  speckle_version = as.character(utils::packageVersion("speckle")),
  stringsAsFactors = FALSE)
write_tsv(manifest, file.path(output_root, "manifests", "run_manifest.tsv"))
utils::capture.output(sessionInfo(), file = file.path(output_root, "manifests", "sessionInfo.txt"))
plot_harmonized_results(annotation_root, output_root)

cat("Completed", nrow(effects), "asin and", nrow(sensitivity), "logit rows.\n")
print(table(effects$model_status, useNA = "ifany"))
