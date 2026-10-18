# scFactorial 0.2.1.9000

* Added `audit_sample_design()` and `SampleDesignAudit` for explicit
  independent-sampling declarations, cell-count eligibility, four-group
  replication, estimability, and rejection of unsupported correlated/batch
  designs. Unknown batch/cell-count information is reported as unassessed.
* Added `pseudobulk_from_matrix()` for raw matrix or named matrix-list input
  without constructing a Seurat object. STOP strata are excluded; exploratory
  admission is explicit and model outputs preserve the exploratory label.
* Added the matrix-input tutorial, invalid-design tests, direct edgeR
  regression, and a reproducible GSE217160 Macrophage example with historical
  edgeR, DESeq2 and GSVA/limma comparisons.

# scFactorial 0.2.0.9000

* Single-study pre-ranked GSEA now defaults to the DESeq2 interaction Wald
  statistic or edgeR `sign(logFC) * sqrt(F)` for explicitly recorded 1-df
  quasi-likelihood tests; non-1-df edgeR tests are rejected for this ranking.
* Added `compare_study_enrichment()` and `PathwayConcordanceResult` for
  descriptive cross-study NES direction concordance and pairwise leading-edge
  overlap without treating NES as a formally meta-analyzable effect size.
* Added conservative ImmGen major/subtype harmonisation scripts with exact
  observed-label mappings, study-level DC marker gates, barcode-keyed metadata
  sidecars, and subtype availability audits.
* Added `fit_abundance_interaction()` and `AbundanceInteractionResult` for
  propeller transformations followed by a limma 2 x 2 interaction contrast,
  strict independence/QC STOP rules, and leave-one-sample-out diagnostics.

* Added experimental GSVA/ssGSEA program scoring, limma factorial interaction,
  and random-effects program meta-analysis APIs.
* `make_pseudobulk()` now defaults to cell-type-specific sample eligibility.
  Use `sample_filter = "strict_all_samples"` to reproduce version 0.1 filtering.
* PseudoBulk schema 0.2 stores per-cell-type sample metadata and sample QC;
  `read_scfactorial()` migrates recoverable schema 0.1 objects.

# scFactorial 0.1.0.9000

* Initialized the standard R package structure.
* Migrated the validated pseudobulk, interaction, enrichment, conservation,
  and random-effects meta-analysis modules into package source files.
* Added S3 contracts for DesignSummary, PseudoBulk, InteractionResult,
  EnrichmentResult, DrugResult, MetaResult, and AnalysisResult.
* Added common status, provenance, validation, printing, summary, and table
  conversion behavior for scFactorial result objects.
* Defined the public modular API for design checking, pseudobulk aggregation,
  DESeq2 interaction fitting, fgsea enrichment, optional ASGARD drug
  repositioning, and REML cross-study Meta-analysis.
* Added AnalysisResult orchestration, accessors, validated RDS persistence, and
  within-cell-type BH adjustment across successfully fitted Meta genes.
