get_validation_study_paths <- function(study) {
  configured_path <- Sys.getenv("SCFACTORIAL_DATA_PATH", unset = "")
  if (nzchar(configured_path)) {
    configured_path <- path.expand(configured_path)
    if (dir.exists(configured_path)) {
      configured_path <- file.path(configured_path, study)
    }
    configured_extension <- tolower(tools::file_ext(configured_path))
    if (configured_extension %in% c("rds", "qs")) {
      configured_path <- sub(paste0("\\.", configured_extension, "$"), "", configured_path, ignore.case = TRUE)
    }
    return(list(
      rds = paste0(configured_path, ".rds"),
      qs = paste0(configured_path, ".qs")
    ))
  }
  list(
    rds = file.path("inst", "extdata", paste0(study, ".rds")),
    qs = file.path("inst", "extdata", paste0(study, ".qs"))
  )
}

prepare_validation_seurat <- function(seu) {
  mode <- Sys.getenv("SCFACTORIAL_INFER_CONDITION", unset = "")
  if (!nzchar(mode)) {
    return(seu)
  }
  if (!identical(mode, "sample_prefix")) {
    stop("Unknown SCFACTORIAL_INFER_CONDITION mode: ", mode, ".", call. = FALSE)
  }

  columns <- validation_columns()
  metadata <- seu[[]]
  if (!columns$sample_col %in% names(metadata)) {
    stop("Cannot infer condition: missing sample column `", columns$sample_col, "`.", call. = FALSE)
  }
  sample_names <- as.character(metadata[[columns$sample_col]])
  condition <- rep(NA_character_, length(sample_names))
  condition[grepl("^(control|ctrl)", sample_names, ignore.case = TRUE)] <- "Control"
  condition[grepl("^ICB", sample_names, ignore.case = TRUE)] <- "ConditionA"
  condition[grepl("^(drug|partner)", sample_names, ignore.case = TRUE)] <- "ConditionB"
  condition[grepl("^(comb|combo|combination)", sample_names, ignore.case = TRUE)] <- "Combination"
  unknown <- sort(unique(sample_names[is.na(condition)]))
  if (length(unknown) > 0L) {
    stop("Cannot infer condition for: ", paste(unknown, collapse = ", "), ".", call. = FALSE)
  }
  seu[[columns$condition_col]] <- condition
  seu
}

load_validation_seurat <- function(study) {
  paths <- get_validation_study_paths(study)
  if (file.exists(paths$rds)) {
    return(readRDS(paths$rds))
  }
  if (file.exists(paths$qs)) {
    if (!requireNamespace("qs", quietly = TRUE)) {
      stop("Found ", paths$qs, " but package `qs` is not installed.", call. = FALSE)
    }
    return(qs::qread(paths$qs))
  }
  stop(
    "No validation dataset found for ", study, ". Expected one of: ",
    paths$rds, ", ", paths$qs, ".",
    call. = FALSE
  )
}

validation_output_dir <- function(study, module) {
  path <- file.path("results", "validation", study, module)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}

validation_condition_map <- function() {
  map_text <- Sys.getenv("SCFACTORIAL_CONDITION_MAP", unset = "")
  if (!nzchar(map_text)) {
    return(NULL)
  }
  pairs <- strsplit(map_text, ",", fixed = TRUE)[[1]]
  keys <- trimws(sub("=.*$", "", pairs))
  values <- trimws(sub("^[^=]*=", "", pairs))
  stats::setNames(values, keys)
}

validation_columns <- function() {
  list(
    sample_col = Sys.getenv("SCFACTORIAL_SAMPLE_COL", unset = "sample"),
    condition_col = Sys.getenv("SCFACTORIAL_CONDITION_COL", unset = "condition"),
    celltype_col = Sys.getenv("SCFACTORIAL_CELLTYPE_COL", unset = "celltype"),
    assay = Sys.getenv("SCFACTORIAL_ASSAY", unset = "RNA")
  )
}

write_validation_artifacts <- function(output_dir, prefix, object, summary) {
  saveRDS(object, file.path(output_dir, paste0(prefix, ".rds")))
  utils::write.csv(summary, file.path(output_dir, paste0(prefix, "_summary.csv")), row.names = FALSE)
}

load_validation_artifact <- function(study, module, prefix = module) {
  path <- file.path("results", "validation", study, module, paste0(prefix, ".rds"))
  if (!file.exists(path)) {
    stop("Missing prerequisite validation artifact: ", path, ".", call. = FALSE)
  }
  readRDS(path)
}

validation_gene_sets <- function(ranked, size = 30L) {
  genes <- names(ranked)
  size <- min(as.integer(size), floor(length(genes) / 3L))
  if (size < 2L) stop("Too few ranked genes to construct validation pathways.", call. = FALSE)
  list(
    high_rank = genes[seq_len(size)],
    low_rank = tail(genes, size),
    mixed_rank = genes[unique(round(seq(1, length(genes), length.out = size)))]
  )
}

write_validation_checks <- function(output_dir, prefix, checks) {
  utils::write.csv(checks, file.path(output_dir, paste0(prefix, "_checks.csv")), row.names = FALSE)
  if (!all(checks$passed)) {
    failed <- checks$check[!checks$passed]
    stop(prefix, " validation failed: ", paste(failed, collapse = ", "), ".", call. = FALSE)
  }
}
