#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
study <- if (length(args) >= 1L) args[[1L]] else stop("Usage: Rscript analysis/validation/run_validation.R <study|all> <module|all>", call. = FALSE)
module <- if (length(args) >= 2L) args[[2L]] else "all"

scripts <- c(
  design = "analysis/validation/01_validate_design.R",
  pseudobulk = "analysis/validation/02_validate_pseudobulk.R",
  interaction = "analysis/validation/03_validate_interaction.R",
  enrichment = "analysis/validation/04_validate_enrichment.R",
  meta = "analysis/validation/05_validate_meta.R",
  pipeline = "analysis/validation/06_validate_pipeline.R"
)

studies <- if (identical(study, "all")) {
  env_studies <- Sys.getenv("SCFACTORIAL_STUDIES", unset = "")
  if (!nzchar(env_studies)) {
    stop("Set SCFACTORIAL_STUDIES when using `all`.", call. = FALSE)
  }
  trimws(strsplit(env_studies, ",", fixed = TRUE)[[1]])
} else {
  study
}

modules <- if (identical(module, "all")) names(scripts) else module
unknown <- setdiff(modules, names(scripts))
if (length(unknown) > 0L) {
  stop("Unknown module(s): ", paste(unknown, collapse = ", "), ".", call. = FALSE)
}

for (study_id in studies) {
  for (module_id in modules) {
    status <- system2("Rscript", c(scripts[[module_id]], study_id))
    if (!identical(status, 0L)) {
      stop("Validation failed for study ", study_id, " module ", module_id, ".", call. = FALSE)
    }
  }
}

message("Validation completed.")
