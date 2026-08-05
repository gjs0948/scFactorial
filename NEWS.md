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
