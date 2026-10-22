empty_failures <- function() {
  data.frame(
    celltype = character(),
    stage = character(),
    error = character(),
    stringsAsFactors = FALSE
  )
}
mock_design_summary <- function(balanced = TRUE, fail = FALSE) {
  conditions <- c("Control", "ConditionA", "ConditionB", "Combination")
  design_table <- data.frame(
    condition = conditions,
    ConditionA = c(FALSE, TRUE, FALSE, TRUE),
    ConditionB = c(FALSE, FALSE, TRUE, TRUE),
    n_samples = rep(3L, 4),
    n_cells = rep(100L, 4)
  )
  sample_summary <- data.frame(
    sample = paste0("sample", seq_len(12)),
    condition = rep(conditions, each = 3),
    ConditionA = rep(c(FALSE, TRUE, FALSE, TRUE), each = 3),
    ConditionB = rep(c(FALSE, FALSE, TRUE, TRUE), each = 3),
    n_cells = rep(100L, 12)
  )
  cell_metadata <- data.frame(
    cell = paste0("cell", seq_len(12)),
    sample = sample_summary$sample,
    condition = sample_summary$condition,
    celltype = rep("T cells", 12)
  )
  celltype_summary <- data.frame(
    celltype = rep("T cells", 4),
    condition = conditions,
    n_samples = rep(3L, 4),
    n_cells = rep(100L, 4)
  )
  qc <- data.frame(
    check = "minimum_samples",
    passed = !fail,
    severity = "ERROR",
    observed = if (fail) "2" else "3",
    required = "3",
    message = if (fail) "Too few samples" else "Design requirement met"
  )
  messages <- if (balanced) {
    NULL
  } else {
    data.frame(
      level = "WARNING",
      stage = "design",
      item = "balance",
      message = "Condition sample counts are unequal"
    )
  }
  scFactorial:::.new_design_summary(
    design_table = design_table,
    sample_summary = sample_summary,
    celltype_summary = celltype_summary,
    cell_metadata = cell_metadata,
    qc = qc,
    balanced = balanced,
    parameters = list(min_samples = 3L),
    messages = messages
  )
}

mock_pseudobulk <- function(partial = FALSE, fail = FALSE) {
  retained <- if (fail) character() else "T cells"
  counts <- if (fail) list() else list(
    `T cells` = matrix(
      1:24,
      nrow = 2,
      dimnames = list(c("GeneA", "GeneB"), paste0("sample", seq_len(12)))
    )
  )
  celltypes <- c(retained, if (partial || fail) "Myeloid" else character())
  qc <- data.frame(
    celltype = celltypes,
    retained = celltypes %in% retained,
    reason = ifelse(celltypes %in% retained, NA_character_, "min_cells_per_sample")
  )
  scFactorial:::.new_pseudobulk(
    counts = counts,
    sample_data = mock_design_summary()$sample_summary,
    design_table = mock_design_summary()$design_table,
    celltype_qc = qc,
    aggregation = list(assay = "RNA", method = "sum")
  )
}

mock_effect_table <- function() {
  data.frame(
    gene = c("GeneA", "GeneB"),
    base_mean = c(100, 80),
    log2_fold_change = c(1.2, -0.8),
    standard_error = c(0.2, 0.3),
    statistic = c(1.2, -0.8) / c(0.2, 0.3),
    statistic_type = "wald_z",
    precision_source = "DESeq2_Wald_lfcSE",
    effect_source = "DESeq2_results_unshrunk",
    p_value = c(1e-5, 0.01),
    fdr = c(2e-5, 0.02)
  )
}

mock_interaction_result <- function() {
  fit <- list(
    model = structure(list(counts = matrix(1, 2, 2)), class = "mockDESeqDataSet"),
    transform = structure(list(values = matrix(1, 2, 2)), class = "mockDESeqTransform"),
    coefficient_names = c(
      main_a = "ConditionA_TRUE_vs_FALSE",
      main_b = "ConditionB_TRUE_vs_FALSE",
      interaction = "ConditionATRUE.ConditionBTRUE"
    ),
    effects = list(
      main_a = mock_effect_table(),
      main_b = mock_effect_table(),
      interaction = mock_effect_table()
    )
  )
  scFactorial:::.new_interaction_result(
    method = "DESeq2",
    design_formula = ~ ConditionA * ConditionB,
    sample_data = mock_design_summary()$sample_summary,
    celltype_results = list(`T cells` = fit),
    failures = empty_failures(),
    pseudobulk_qc = mock_pseudobulk()$celltype_qc
  )
}

mock_enrichment_result <- function() {
  table <- data.frame(
    pathway = "PathwayA",
    es = 0.7,
    nes = 1.8,
    p_value = 0.001,
    fdr = 0.01,
    pathway_size = 20L,
    leading_edge = I(list(c("GeneA", "GeneB")))
  )
  scFactorial:::.new_enrichment_result(
    method = "fgsea",
    source = list(class = "InteractionResult", effect = "interaction"),
    results = list(`T cells` = table),
    ranked_statistics = list(`T cells` = c(GeneA = 1.2, GeneB = -0.8)),
    gene_set_summary = data.frame(pathway = "PathwayA", pathway_size = 20L),
    failures = empty_failures()
  )
}

mock_drug_result <- function(fail = FALSE) {
  celltype_results <- data.frame(
    drug = character(), drug_id = character(), cell_type = character(),
    tissue = character(), p_value = numeric(), fdr = numeric()
  )
  aggregate_results <- data.frame(
    drug = character(), tissue = character(), celltypes_used = character(),
    therapeutic_score = numeric(), p_value = numeric(), fdr = numeric()
  )
  if (!fail) {
    celltype_results <- data.frame(
      drug = "DrugA", drug_id = "D1", cell_type = "T cells",
      tissue = "lung", p_value = 0.01, fdr = 0.05
    )
  }
  failures <- if (fail) {
    data.frame(celltype = "T cells", stage = "ASGARD", error = "Backend failed")
  } else {
    empty_failures()
  }
  scFactorial:::.new_drug_result(
    method = "ASGARD",
    celltype_results = celltype_results,
    aggregate_results = aggregate_results,
    signature_summary = data.frame(celltype = "T cells", n_genes = 2L),
    context = list(tissue = "lung"),
    failures = failures
  )
}

mock_meta_result <- function() {
  summary <- data.frame(
    gene = "GeneA", consensus_effect = 1.1, standard_error = 0.2,
    ci_lower = 0.7, ci_upper = 1.5, statistic = 5.5, p_value = 1e-5,
    fdr = 2e-5, tau2 = 0.01, i2 = 10, h2 = 1.1, qe = 2,
    qe_p_value = 0.4, n_studies = 3L, direction_consistency = 1
  )
  celltype <- list(
    summary = summary,
    models = list(GeneA = structure(list(), class = "mockRma")),
    leave_one_out = list(GeneA = data.frame(study = c("S1", "S2", "S3"))),
    study_data = data.frame(
      gene = rep("GeneA", 3), study = c("S1", "S2", "S3"),
      effect = c(1, 1.2, 1.1), standard_error = rep(0.2, 3)
    )
  )
  scFactorial:::.new_meta_result(
    method = "REML",
    study_ids = c("S1", "S2", "S3"),
    celltype_availability = data.frame(
      celltype = "T cells", n_studies = 3L, eligible = TRUE
    ),
    celltype_results = list(`T cells` = celltype),
    failures = empty_failures()
  )
}
