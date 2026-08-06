#' Run optional ASGARD drug repositioning
#'
#' @param interaction An InteractionResult object.
#' @param design The matching DesignSummary object.
#' @param tissue One tissue name understood by the supplied ASGARD reference.
#' @param cases Character vector defining case groups for ASGARD scoring.
#' @param reference_profiles An ASGARD reference-profile object, an RDS file,
#'   or a directory containing `<tissue>_cmap.ref.profiles.rds`.
#' @param gctx_paths Named list with `gse92742` and `gse70138` GCTX paths.
#' @param gene_map Optional named character vector mapping input gene symbols to
#'   the gene symbols used by ASGARD, for example mouse to human symbols.
#' @param method Drug-repositioning method. Version 0.1 supports `ASGARD`.
#' @param connectivity Connectivity direction passed to ASGARD.
#' @param drug_type Drug collection passed to ASGARD.
#' @param effect Factorial effect used as the disease signature.
#' @param keep_raw Retain backend-specific results in the DrugResult.
#' @param verbose Emit progress messages.
#'
#' @return A DrugResult object.
#' @export
run_drug_reposition <- function(
    interaction,
    design,
    tissue,
    cases,
    reference_profiles,
    gctx_paths,
    gene_map = NULL,
    method = "ASGARD",
    connectivity = c("negative", "positive"),
    drug_type = "FDA",
    effect = c("interaction", "main_a", "main_b"),
    keep_raw = FALSE,
    verbose = TRUE) {
  validate_interaction_result(interaction)
  validate_design_summary(design)
  if (interaction$status == "FAIL") {
    .scf_stop("Cannot reposition drugs from a FAIL InteractionResult.")
  }
  if (design$status == "FAIL") {
    .scf_stop("`design` must have PASS status.")
  }
  if (!setequal(interaction$sample_data$sample, design$sample_summary$sample)) {
    .scf_stop("`interaction` and `design` contain different biological samples.")
  }
  .scf_assert_scalar(method, "method", "character")
  if (!identical(method, "ASGARD")) {
    .scf_stop("Version 0.1 supports only `method = \"ASGARD\"`.")
  }
  connectivity <- match.arg(connectivity)
  effect <- match.arg(effect)
  .scf_assert_scalar(tissue, "tissue", "character")
  .scf_assert_scalar(drug_type, "drug_type", "character")
  .scf_assert_scalar(keep_raw, "keep_raw", "logical")
  .scf_assert_scalar(verbose, "verbose", "logical")
  if (!is.character(cases) || length(cases) == 0L || anyNA(cases) ||
      any(!nzchar(cases))) {
    .scf_stop("`cases` must be a non-empty character vector.")
  }
  available_samples <- unique(as.character(design$sample_summary$sample))
  invalid_cases <- setdiff(cases, available_samples)
  if (length(invalid_cases) > 0L) {
    .scf_stop("`cases` contains sample(s) absent from `design`: ",
              paste(invalid_cases, collapse = ", "), ".")
  }
  .scf_assert_named_list(gctx_paths, "gctx_paths")
  missing_names <- setdiff(c("gse92742", "gse70138"), names(gctx_paths))
  if (length(missing_names) > 0L) {
    .scf_stop("`gctx_paths` is missing: ", paste(missing_names, collapse = ", "), ".")
  }
  missing_gctx <- c("gse92742", "gse70138")[
    !vapply(gctx_paths[c("gse92742", "gse70138")], function(x) {
      is.character(x) && length(x) == 1L && !is.na(x) && file.exists(x)
    }, logical(1))
  ]
  if (length(missing_gctx) > 0L) {
    .scf_stop("Missing GCTX file(s): ", paste(missing_gctx, collapse = ", "), ".")
  }
  .scf_require_namespace("Asgard")

  profiles <- .scf_read_reference_profiles(reference_profiles, tissue)
  gene_list <- .scf_as_asgard_signatures(interaction, effect, gene_map)
  signature_summary <- data.frame(
    celltype = names(gene_list),
    n_genes = vapply(gene_list, nrow, integer(1)),
    effect = effect,
    stringsAsFactors = FALSE
  )
  if (verbose) message("Running ASGARD drug identification for ", length(gene_list), " cell type(s).")
  identified <- tryCatch(
    Asgard::GetDrug(
      gene.data = gene_list,
      drug.ref.profiles = profiles,
      repurposing.unit = "drug",
      connectivity = connectivity,
      drug.type = drug_type
    ),
    error = function(error) error
  )
  if (inherits(identified, "error")) {
    return(.new_drug_result(
      method = method,
      celltype_results = .scf_empty_drug_celltype(),
      aggregate_results = .scf_empty_drug_aggregate(),
      signature_summary = signature_summary,
      context = .scf_drug_context(tissue, cases),
      raw_results = if (keep_raw) list(error = identified) else NULL,
      failures = data.frame(
        celltype = "all", stage = "ASGARD GetDrug",
        error = conditionMessage(identified), stringsAsFactors = FALSE
      ),
      parameters = .scf_drug_parameters(method, connectivity, drug_type, effect),
      provenance = .scf_new_provenance(match.call())
    ))
  }
  identified <- .scf_name_asgard_celltypes(identified, names(gene_list))
  celltype_results <- .scf_standardize_asgard_celltype(identified, tissue)
  if (verbose) message("Running ASGARD therapeutic scoring.")
  cell_metadata <- design$cell_metadata
  cell_metadata$cluster <- cell_metadata$celltype
  scored <- tryCatch(
    Asgard::DrugScore(
      cell_metadata = cell_metadata,
      cluster_degs = gene_list,
      cluster_drugs = identified,
      tissue = tissue,
      case = cases,
      gse92742_gctx_path = gctx_paths$gse92742,
      gse70138_gctx_path = gctx_paths$gse70138
    ),
    error = function(error) error
  )
  failures <- .scf_empty_failures()
  aggregate_results <- .scf_empty_drug_aggregate()
  if (inherits(scored, "error")) {
    failures <- data.frame(
      celltype = "aggregate", stage = "ASGARD DrugScore",
      error = conditionMessage(scored), stringsAsFactors = FALSE
    )
  } else {
    aggregate_results <- .scf_standardize_asgard_aggregate(
      scored, names(gene_list), tissue
    )
  }
  .new_drug_result(
    method = method,
    celltype_results = celltype_results,
    aggregate_results = aggregate_results,
    signature_summary = signature_summary,
    context = .scf_drug_context(tissue, cases),
    raw_results = if (keep_raw) list(identified = identified, scored = scored) else NULL,
    failures = failures,
    parameters = .scf_drug_parameters(method, connectivity, drug_type, effect),
    provenance = .scf_new_provenance(match.call())
  )
}

#' Build ASGARD signatures from factorial effects
#'
#' @param interaction An InteractionResult object.
#' @param effect Factorial effect used as the signature.
#' @param gene_map Optional named character vector mapping input symbols to
#'   ASGARD-compatible human symbols.
#'
#' @return A named list of ASGARD signature data frames.
#' @export
build_drug_signatures <- function(
    interaction,
    effect = c("interaction", "main_a", "main_b"),
    gene_map = NULL) {
  validate_interaction_result(interaction)
  effect <- match.arg(effect)
  .scf_as_asgard_signatures(interaction, effect, gene_map)
}

.scf_name_asgard_celltypes <- function(x, celltypes) {
  if (!is.list(x) || length(x) != length(celltypes)) {
    .scf_stop("ASGARD GetDrug output must contain one table per input cell type.")
  }
  if (is.null(names(x)) || any(!nzchar(names(x)))) {
    names(x) <- celltypes
  }
  if (!identical(names(x), celltypes)) {
    .scf_stop("ASGARD GetDrug cell types do not match the input signatures.")
  }
  x
}

.scf_as_asgard_signatures <- function(interaction, effect, gene_map = NULL) {
  if (!is.null(gene_map)) {
    if (!is.character(gene_map) || is.null(names(gene_map))) {
      .scf_stop("`gene_map` must be a named character vector.")
    }
    if (anyNA(names(gene_map)) || any(!nzchar(names(gene_map))) ||
        anyDuplicated(names(gene_map))) {
      .scf_stop("`gene_map` names must be unique and non-empty.")
    }
  }
  output <- lapply(interaction$successful_celltypes, function(celltype) {
    table <- interaction$celltype_results[[celltype]]$effects[[effect]]
    keep <- !is.na(table$gene) & nzchar(table$gene) &
      is.finite(table$log2_fold_change)
    table <- table[keep, , drop = FALSE]
    genes <- as.character(table$gene)
    if (!is.null(gene_map)) {
      genes <- unname(gene_map[genes])
      keep_mapped <- !is.na(genes) & nzchar(genes)
      table <- table[keep_mapped, , drop = FALSE]
      genes <- genes[keep_mapped]
    }
    if (length(genes) > 0L) {
      keep_unique <- !duplicated(genes[order(-abs(table$log2_fold_change), seq_along(genes))])
      selected <- order(-abs(table$log2_fold_change), seq_along(genes))[keep_unique]
      selected <- sort(selected)
      table <- table[selected, , drop = FALSE]
      genes <- genes[selected]
    }
    value <- data.frame(
      score = table$log2_fold_change,
      P.Value = table$p_value,
      adj.P.Val = table$fdr,
      row.names = genes,
      stringsAsFactors = FALSE
    )
    value
  })
  names(output) <- interaction$successful_celltypes
  output
}

.scf_read_reference_profiles <- function(x, tissue) {
  if (!is.character(x)) return(x)
  if (length(x) != 1L || is.na(x)) {
    .scf_stop("`reference_profiles` must be one path or an in-memory object.")
  }
  path <- if (dir.exists(x)) {
    file.path(x, paste0(tissue, "_cmap.ref.profiles.rds"))
  } else {
    x
  }
  if (!file.exists(path)) .scf_stop("Reference profile file does not exist: ", path, ".")
  readRDS(path)
}

.scf_standardize_asgard_celltype <- function(x, tissue) {
  if (!is.list(x) || is.null(names(x))) {
    .scf_stop("ASGARD GetDrug output must be a named list by cell type.")
  }
  tables <- Map(function(table, celltype) {
    table <- as.data.frame(table)
    data.frame(
      drug = as.character(.scf_pick_column(table, c("Drug.name", "drug_name", "drug"))),
      drug_id = as.character(.scf_pick_column(table, c("Drug.id", "drug_id", "id"))),
      cell_type = celltype,
      tissue = tissue,
      p_value = as.numeric(.scf_pick_column(table, c("P.value", "p_value", "pvalue"))),
      fdr = as.numeric(.scf_pick_column(table, c("FDR", "fdr", "padj"))),
      stringsAsFactors = FALSE
    )
  }, x, names(x))
  dplyr::bind_rows(tables)
}

.scf_standardize_asgard_aggregate <- function(x, celltypes, tissue) {
  table <- as.data.frame(x)
  drugs <- rownames(table)
  if (is.null(drugs) || identical(drugs, as.character(seq_len(nrow(table))))) {
    drugs <- .scf_pick_column(table, c("Drug.name", "drug_name", "drug"))
  }
  output <- data.frame(
    drug = as.character(drugs),
    tissue = tissue,
    celltypes_used = paste(celltypes, collapse = ","),
    therapeutic_score = as.numeric(.scf_pick_column(
      table, c("Drug.therapeutic.score", "drug_therapeutic_score", "therapeutic_score")
    )),
    p_value = as.numeric(.scf_pick_column(table, c("P.value", "p_value", "pvalue"))),
    fdr = as.numeric(.scf_pick_column(table, c("FDR", "fdr", "padj"))),
    stringsAsFactors = FALSE
  )
  output[order(-output$therapeutic_score, output$fdr, output$drug,
               na.last = TRUE), , drop = FALSE]
}

.scf_pick_column <- function(x, candidates) {
  found <- candidates[candidates %in% names(x)]
  if (length(found) == 0L) {
    .scf_stop("Backend output is missing column; expected one of: ",
              paste(candidates, collapse = ", "), ".")
  }
  x[[found[[1L]]]]
}

.scf_empty_drug_celltype <- function() {
  data.frame(
    drug = character(), drug_id = character(), cell_type = character(),
    tissue = character(), p_value = numeric(), fdr = numeric(),
    stringsAsFactors = FALSE
  )
}

.scf_empty_drug_aggregate <- function() {
  data.frame(
    drug = character(), tissue = character(), celltypes_used = character(),
    therapeutic_score = numeric(), p_value = numeric(), fdr = numeric(),
    stringsAsFactors = FALSE
  )
}

.scf_drug_parameters <- function(method, connectivity, drug_type, effect) {
  list(
    method = method, connectivity = connectivity,
    drug_type = drug_type, effect = effect
  )
}

.scf_drug_context <- function(tissue, cases) {
  list(
    tissue = tissue,
    cases = cases,
    scoring_interpretation = paste(
      "ASGARD DrugScore uses -DEG x drug response and a treated-DEG ratio;",
      "the therapeutic score is not a pure positive-connectivity simulation score."
    )
  )
}
