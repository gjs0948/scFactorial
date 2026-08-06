#' Score positive simulation of an interaction signature
#'
#' Computes an ASGARD-style drug score in which a gene is counted when the
#' drug response has the same direction as the supplied interaction effect.
#'
#' @param cell_metadata Cell-level metadata containing `sample` and `cluster`.
#' @param cluster_degs Named list of ASGARD signature tables with `score` and
#'   `adj.P.Val` columns.
#' @param cluster_drugs Named list returned by `Asgard::GetDrug()`.
#' @param tissue Tissue used to select LINCS cell lines.
#' @param cases Character vector of case sample names used for cell proportions.
#' @param gctx_paths Named list containing `gse92742` and `gse70138` paths.
#' @param fda_only Restrict candidates to ASGARD's FDA drug collection.
#' @param verbose Emit progress messages.
#'
#' @return A list with cell-type and aggregate positive-simulation results.
#' @export
score_positive_simulation <- function(
    cell_metadata,
    cluster_degs,
    cluster_drugs,
    tissue,
    cases,
    gctx_paths,
    fda_only = TRUE,
    verbose = TRUE) {
  .scf_validate_positive_inputs(
    cell_metadata, cluster_degs, cluster_drugs, tissue, cases, gctx_paths,
    fda_only, verbose
  )
  .scf_require_namespace("Asgard")
  resources <- .scf_asgard_resources()

  metadata <- cell_metadata[cell_metadata$sample %in% cases, , drop = FALSE]
  cluster_sizes <- table(metadata$cluster)
  cluster_sizes <- cluster_sizes[cluster_sizes > 3L]
  clusters <- intersect(names(cluster_degs), names(cluster_sizes))
  clusters <- intersect(clusters, names(cluster_drugs))
  if (length(clusters) == 0L) {
    .scf_stop("No input cluster has more than three cells in `cases`.")
  }
  cluster_prop <- round(100 * cluster_sizes[clusters] / nrow(metadata), 2)
  cluster_degs <- cluster_degs[clusters]
  cluster_drugs <- cluster_drugs[clusters]

  candidates <- Map(function(table, cluster) {
    table <- as.data.frame(table)
    drug <- as.character(.scf_pick_column(table, c("Drug.name", "drug_name", "drug")))
    keep <- !duplicated(drug)
    table <- table[keep, , drop = FALSE]
    drug <- drug[keep]
    if (fda_only) {
      keep <- drug %in% resources$FDA.drug
      table <- table[keep, , drop = FALSE]
      drug <- drug[keep]
    }
    data.frame(
      drug = drug,
      cell_type = cluster,
      cluster_proportion = as.numeric(cluster_prop[[cluster]]) / 100,
      getdrug_p_value = as.numeric(.scf_pick_column(
        table, c("P.value", "p_value", "pvalue")
      )),
      getdrug_fdr = as.numeric(.scf_pick_column(table, c("FDR", "fdr", "padj"))),
      stringsAsFactors = FALSE
    )
  }, cluster_drugs, names(cluster_drugs))
  candidate_table <- dplyr::bind_rows(candidates)
  drugs <- unique(candidate_table$drug)
  if (length(drugs) == 0L) .scf_stop("No candidate drug remains after filtering.")

  if (verbose) message("Reading LINCS profiles for ", length(drugs), " drug(s).")
  profiles <- .scf_load_lincs_profiles(
    drugs, tissue, gctx_paths, resources
  )
  if (ncol(profiles$response) == 0L) {
    .scf_stop("No LINCS profile matches the candidate drugs and tissue.")
  }

  rows <- lapply(seq_len(nrow(candidate_table)), function(i) {
    candidate <- candidate_table[i, , drop = FALSE]
    drug_columns <- profiles$metadata$sig_id[profiles$metadata$pert_iname == candidate$drug]
    drug_columns <- intersect(drug_columns, colnames(profiles$response))
    deg <- cluster_degs[[candidate$cell_type]]
    deg <- deg[is.finite(deg$score) & !is.na(deg$adj.P.Val) &
                 deg$adj.P.Val < 0.05, , drop = FALSE]
    response <- if (length(drug_columns) == 1L) {
      profiles$response[, drug_columns]
    } else if (length(drug_columns) > 1L) {
      rowMeans(profiles$response[, drug_columns, drop = FALSE], na.rm = TRUE)
    } else {
      numeric()
    }
    overlap <- intersect(rownames(deg), names(response))
    direction <- .scf_positive_direction_counts(
      deg[overlap, "score"], response[overlap]
    )
    n_overlap <- direction$overlapping_genes
    n_positive <- direction$same_direction_genes
    n_reverse <- direction$reverse_direction_genes
    n_zero <- direction$zero_response_genes
    ratio <- direction$same_direction_ratio
    fdr_weight <- .scf_positive_fdr_weight(candidate$getdrug_fdr)
    contribution <- candidate$cluster_proportion * fdr_weight * ratio
    data.frame(
      candidate,
      significant_degs = nrow(deg),
      overlapping_genes = n_overlap,
      same_direction_genes = n_positive,
      reverse_direction_genes = n_reverse,
      zero_response_genes = n_zero,
      same_direction_ratio = ratio,
      score_contribution = contribution,
      stringsAsFactors = FALSE
    )
  })
  celltype_results <- dplyr::bind_rows(rows)
  aggregate_results <- .scf_aggregate_positive_scores(celltype_results, tissue)

  structure(
    list(
      method = "ASGARD-style positive simulation",
      celltype_results = celltype_results,
      aggregate_results = aggregate_results,
      parameters = list(
        tissue = tissue,
        cases = cases,
        fda_only = fda_only,
        deg_fdr_threshold = 0.05,
        direction_rule = "interaction_score * drug_response > 0"
      )
    ),
    class = "PositiveSimulationScore"
  )
}

.scf_positive_fdr_weight <- function(fdr) {
  if (length(fdr) != 1L || !is.finite(fdr) || fdr < 0 || fdr > 1) return(0)
  -log10(max(fdr, .Machine$double.xmin))
}

.scf_positive_direction_counts <- function(effect, response) {
  product <- effect * response
  product <- product[is.finite(product)]
  n <- length(product)
  positive <- sum(product > 0)
  list(
    overlapping_genes = n,
    same_direction_genes = positive,
    reverse_direction_genes = sum(product < 0),
    zero_response_genes = sum(product == 0),
    same_direction_ratio = if (n > 0L) positive / n else 0
  )
}

.scf_validate_positive_inputs <- function(
    cell_metadata, cluster_degs, cluster_drugs, tissue, cases, gctx_paths,
    fda_only, verbose) {
  .scf_assert_columns(cell_metadata, c("sample", "cluster"), "cell_metadata")
  .scf_assert_named_list(cluster_degs, "cluster_degs")
  .scf_assert_named_list(cluster_drugs, "cluster_drugs")
  if (!identical(names(cluster_degs), names(cluster_drugs))) {
    .scf_stop("`cluster_degs` and `cluster_drugs` must have identical names.")
  }
  for (cluster in names(cluster_degs)) {
    .scf_assert_columns(cluster_degs[[cluster]], c("score", "adj.P.Val"),
                        paste0("cluster_degs[[", cluster, "]]"))
  }
  .scf_assert_scalar(tissue, "tissue", "character")
  .scf_assert_scalar(fda_only, "fda_only", "logical")
  .scf_assert_scalar(verbose, "verbose", "logical")
  if (!is.character(cases) || length(cases) == 0L || anyNA(cases) ||
      any(!nzchar(cases))) {
    .scf_stop("`cases` must be a non-empty character vector.")
  }
  invalid_cases <- setdiff(cases, unique(as.character(cell_metadata$sample)))
  if (length(invalid_cases) > 0L) {
    .scf_stop("`cases` contains unknown sample(s): ",
              paste(invalid_cases, collapse = ", "), ".")
  }
  .scf_assert_named_list(gctx_paths, "gctx_paths")
  required <- c("gse92742", "gse70138")
  if (!all(required %in% names(gctx_paths))) {
    .scf_stop("`gctx_paths` must contain `gse92742` and `gse70138`.")
  }
  if (any(!vapply(gctx_paths[required], function(x) {
    is.character(x) && length(x) == 1L && !is.na(x) && file.exists(x)
  }, logical(1)))) {
    .scf_stop("Every GCTX path must identify an existing file.")
  }
  invisible(TRUE)
}

.scf_asgard_resources <- function() {
  environment <- new.env(parent = emptyenv())
  utils::data("FDA_drug", package = "Asgard", envir = environment)
  utils::data("L1000_meta", package = "Asgard", envir = environment)
  required <- c(
    "FDA.drug", "cell_data", "col_meta_GSE92742", "col_meta_GSE70138",
    "gene_meta"
  )
  missing <- required[!vapply(required, exists, logical(1), envir = environment,
                              inherits = FALSE)]
  if (length(missing) > 0L) {
    .scf_stop("Asgard data resource(s) unavailable: ",
              paste(missing, collapse = ", "), ".")
  }
  mget(required, envir = environment, inherits = FALSE)
}

.scf_load_lincs_profiles <- function(drugs, tissue, gctx_paths, resources) {
  cell_lines <- resources$cell_data$cell_id[
    resources$cell_data$primary_site == tissue
  ]
  parse_gctx <- get("parse_gctx", envir = asNamespace("Asgard"), inherits = TRUE)
  load_one <- function(metadata, path) {
    keep <- metadata$cell_id %in% cell_lines & metadata$pert_iname %in% drugs
    selected <- metadata[keep, c("sig_id", "pert_iname"), drop = FALSE]
    selected <- selected[!duplicated(selected$sig_id), , drop = FALSE]
    if (nrow(selected) == 0L) {
      return(list(response = matrix(numeric(), nrow = 0L, ncol = 0L),
                  metadata = selected))
    }
    matrix <- as.matrix(parse_gctx(path, cid = selected$sig_id)@mat)
    symbols <- resources$gene_meta$pr_gene_symbol[
      match(rownames(matrix), as.character(resources$gene_meta$pr_gene_id))
    ]
    keep_genes <- !is.na(symbols) & nzchar(symbols) & !duplicated(symbols)
    matrix <- matrix[keep_genes, , drop = FALSE]
    rownames(matrix) <- symbols[keep_genes]
    list(response = matrix, metadata = selected)
  }
  first <- load_one(resources$col_meta_GSE92742, gctx_paths$gse92742)
  second <- load_one(resources$col_meta_GSE70138, gctx_paths$gse70138)
  common <- intersect(rownames(first$response), rownames(second$response))
  if (length(common) == 0L) {
    .scf_stop("GSE92742 and GSE70138 have no common response genes.")
  }
  list(
    response = cbind(
      first$response[common, , drop = FALSE],
      second$response[common, , drop = FALSE]
    ),
    metadata = rbind(first$metadata, second$metadata)
  )
}

.scf_combine_fisher <- function(p) {
  p <- p[is.finite(p) & p > 0 & p <= 1]
  if (length(p) == 0L) return(NA_real_)
  if (length(p) == 1L) return(p[[1L]])
  stats::pchisq(-2 * sum(log(p)), df = 2 * length(p), lower.tail = FALSE)
}

.scf_aggregate_positive_scores <- function(x, tissue) {
  split_rows <- split(x, x$drug)
  output <- do.call(rbind, lapply(names(split_rows), function(drug) {
    table <- split_rows[[drug]]
    evaluated <- table$overlapping_genes > 0L
    data.frame(
      drug = drug,
      tissue = tissue,
      celltypes_used = paste(table$cell_type[evaluated], collapse = ","),
      positive_simulation_score = sum(table$score_contribution, na.rm = TRUE),
      combined_p_value = .scf_combine_fisher(table$getdrug_p_value),
      celltypes_evaluated = sum(evaluated),
      overlapping_genes = sum(table$overlapping_genes),
      same_direction_genes = sum(table$same_direction_genes),
      direction_consistency = if (any(evaluated)) {
        mean(table$same_direction_ratio[evaluated] > 0.5)
      } else {
        0
      },
      stringsAsFactors = FALSE
    )
  }))
  rownames(output) <- NULL
  output$combined_fdr <- stats::p.adjust(output$combined_p_value, method = "BH")
  output[order(-output$positive_simulation_score, output$combined_fdr,
               output$drug, na.last = TRUE), , drop = FALSE]
}
