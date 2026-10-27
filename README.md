# scFactorial

scFactorial is a general R package for biological-sample pseudobulk analysis
of single-cell RNA-seq experiments with a 2 x 2 factorial design. It uses
established edgeR QL, DESeq2 Wald and GSVA/ssGSEA plus limma methods; it does
not introduce a new statistical test.

Version **0.2.3 is a release candidate**, prepared 2026-10-27. A local source
archive is not a public release. A verified publication address is pending;
CRAN and Bioconductor submission are separate future decisions.

- [Installation and dependencies](INSTALL.md)
- [Start here: executable Seurat and matrix tutorial](vignettes/getting-started.Rmd)
- [Real text-input example and expected outputs](REAL_DATA_EXAMPLE.md)
- [Integration contract: input, audit, calls, output and errors](vignettes/api-contract.Rmd)
- [Matrix audit details](vignettes/matrix-input.Rmd)
- [Program analysis and advanced Meta](vignettes/program-analysis.Rmd)
- [Changes](NEWS.md)

After installation, use `vignette("getting-started", package = "scFactorial")`.
The package supports Seurat raw-count aggregation and raw gene-by-sample
pseudobulk matrices. The audited matrix entry point is:

```r
library(scFactorial)
# counts: raw integer gene-by-sample matrix; samples: one row per sample
# Declare independence only when supported by experimental records.
pb <- pseudobulk_from_matrix(
  counts, samples, celltype = "Macrophage",
  independent_samples = TRUE,
  independence_source = "Independent animals confirmed in experiment records"
)
pb$design_audit
if (result_status(pb) != "FAIL") {
  fit <- fit_interaction(pb, method = "edgeR")
  result_status(fit)
  fit$failures
  effects <- get_effects(fit, effect = "interaction")
}
```

`samples` contains `sample_id`, binary `factor_A`/`factor_B`, and available
cell-count, subject, pairing and batch information. The model supports
independent samples without batch adjustment. STOP strata are excluded;
EXPLORATORY admission must be explicit. Missing batch/cell-count information
is unassessed. The Seurat convenience pipeline does not perform the full
independence audit; follow the beginner tutorial for audited Seurat analysis.

For ICB combinations use A=ICB, B=Partner. Interaction is betaAB in
`~ A + B + A:B`; Combination versus ICB is betaB + betaAB and has no public
contrast extractor in this version. No interaction on the original mean
scale means `mu11 = mu10 * mu01 / mu00`. Interaction does not establish
pharmacological synergy or clinical benefit.

edgeR preserves native logFC/F/P/FDR and does not infer SE/CI. Gene Meta
requires qualified unshrunk DESeq2 effects and matching Wald SE, without
significance prefiltering. Program SE comes from limma; Meta separates raw/z
scales and scoring methods. Comparability of tissue, annotation, thresholds
and protocols must be established by the analyst.

Cell-proportion and drug-repositioning modules are optional. The historical
[complete workflow](vignettes/complete-workflow.Rmd) covers drug analysis;
these external services are outside the core release validation scope.
