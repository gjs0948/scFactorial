# scFactorial

`scFactorial` is an R package under active development for modular analysis of
single-cell RNA-seq experiments with a 2 x 2 factorial design.

The package operates on Seurat objects and separates design validation,
pseudobulk aggregation, interaction modeling, enrichment, optional drug
repositioning, and cross-study random-effects meta-analysis.

Raw pseudobulk matrices can also be analyzed directly:

```r
audit <- audit_sample_design(
  sample_metadata, independent_samples = TRUE,
  independence_source = "Independent animals confirmed in the experiment records"
)
pb <- pseudobulk_from_matrix(
  counts, sample_metadata, celltype = "Macrophage",
  independent_samples = TRUE,
  independence_source = "Independent animals confirmed in the experiment records"
)
fit <- fit_interaction(pb, method = "edgeR")
effects <- get_effects(fit)$Macrophage
```

Here `counts` is a raw integer gene-by-sample matrix. `sample_metadata` has
`sample_id`, binary `factor_A`/`factor_B`, and optional `subject_id` and
`n_cells`. Only declare independence when supported by experiment records.
STOP strata are excluded, and exploratory admission requires
`include_exploratory = TRUE`. This interface does not fit repeated-measures,
shared-control, or multiple-batch models. Missing batch/cell-count information
is explicitly unassessed. See the [matrix-input tutorial](vignettes/matrix-input.Rmd).

See the [complete workflow](vignettes/complete-workflow.Rmd) for an end-to-end
example covering factorial modeling, enrichment, ASGARD drug repositioning,
and positive simulation of the interaction signature.
