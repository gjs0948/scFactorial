# scFactorial

**Sample-level factorial interaction analysis for single-cell RNA sequencing.**

scFactorial is an R package for analyzing single-cell RNA-seq experiments with
four groups: Control, treatment A, treatment B, and their combination. It
aggregates raw counts by **biological sample and cell type**, then uses
established statistical methods to estimate gene and gene-program interactions.

## Background

Immune checkpoint blockade (ICB) is often studied together with a partner
therapy to investigate changes in the tumor immune microenvironment.
Single-cell RNA-seq can resolve these changes across cell types, but an
important question requires a complete four-group design: **does the effect
of the partner treatment differ depending on whether ICB is present?**

A comparison of Combination versus ICB measures the partner's effect in the
presence of ICB. A factorial interaction additionally compares that effect
with Partner versus Control. scFactorial provides a reproducible workflow for
this analysis, retaining biological samples as replicates rather than treating
individual cells as independent experimental units.

The package was developed in the context of ICB combination studies and also
applies to other independent-sample 2 × 2 experiments. It uses existing
edgeR, DESeq2, GSVA/ssGSEA and limma methods; it does not introduce a new
statistical test.

## What can scFactorial do?

- **Audit the design:** check sample identities, independence declarations,
  four-group replication, cell-count eligibility and model estimability.
- **Prepare pseudobulk data:** aggregate Seurat raw counts by sample and cell
  type, or accept raw gene-by-sample matrices directly.
- **Analyze genes:** fit factorial interactions with edgeR quasi-likelihood
  GLMs or DESeq2 Wald tests.
- **Analyze gene programs:** score predefined gene sets with GSVA or ssGSEA
  and fit continuous-score interactions with limma.
- **Combine comparable studies:** perform gene or program random-effects
  Meta-analysis using eligible effects and matching standard errors.
- **Inspect and export results:** access effects, QC, coverage, model failures,
  enrichment results and schema-validated local result objects.

Cell-proportion analysis and drug repositioning are optional modules. The
core workflow below focuses on gene and program interactions.

## Installation

### Requirements and dependencies

The package declares **R ≥ 4.3.0** and **GSVA ≥ 2.0.0**. Choose a compatible R
and Bioconductor release that provides this GSVA version; the R minimum alone
does not guarantee dependency availability. The recorded validation environment
uses R 4.5.3 on Linux.

Install the required CRAN and Bioconductor dependencies first:

```r
install.packages(c("BiocManager", "remotes"))

BiocManager::install(
  c("BiocParallel", "DESeq2", "dplyr", "edgeR", "fgsea", "GSVA", "limma",
    "Matrix", "metafor", "SeuratObject", "speckle", "statmod"),
  update = FALSE,
  ask = FALSE
)

stopifnot(packageVersion("GSVA") >= "2.0.0")
```

SeuratObject is sufficient for the Seurat object operations used by the core
package. The full Seurat package and Asgard are optional; Asgard is only needed
for the corresponding drug-repositioning workflow. All dependencies listed in
DESCRIPTION's `Imports` are required at installation, even when a particular
analysis does not use them.

### Install from GitHub

Install the version currently available in the repository:

```r
remotes::install_github(
  "gjs0948/scFactorial",
  upgrade = "never",
  build_vignettes = FALSE
)

library(scFactorial)
packageVersion("scFactorial")
```

For a fixed version, supply `ref = "v0.2.3"` after that tag is available on
GitHub. Version 0.2.3 has been prepared locally; this README does not imply
that the tag or a GitHub Release has already been published. No CRAN or
Bioconductor package release is claimed.

### Install a source archive

If you have the reviewed source archive, check its SHA256 against the
accompanying manifest and install it directly:

```r
install.packages("scFactorial_0.2.3.tar.gz", repos = NULL, type = "source")
library(scFactorial)
```

See [INSTALL.md](INSTALL.md) for installation into a separate library and
source-build instructions. GitHub installation above skips vignette building;
use the linked tutorials below, or install with `build_vignettes = TRUE` when
knitr, rmarkdown and Pandoc are available. A clean dependency-environment
rebuild has not yet been validated.

## The four-group design

For an ICB combination study, encode **A = ICB** and **B = Partner**:

| Experimental group | Package condition | A | B |
|---|---|---:|---:|
| Control | `Control` | 0 | 0 |
| ICB | `ConditionA` | 1 | 0 |
| Partner | `ConditionB` | 0 | 1 |
| Combination | `Combination` | 1 | 1 |

The gene model is `~ A + B + A:B` on the log mean scale:

| Question | Model effect | Public accessor |
|---|---|---|
| ICB versus Control | βA | `get_effects(fit, effect = "main_a")` |
| Partner versus Control | βB | `get_effects(fit, effect = "main_b")` |
| Factorial interaction | βAB | `get_effects(fit, effect = "interaction")` |
| Combination versus ICB | βB + βAB | Requires a native engine contrast; no public extractor in 0.2.3 |

With no interaction, the original count means satisfy
`mu11 = mu10 * mu01 / mu00`. An interaction indicates a departure from that
expectation; it does not by itself establish pharmacological synergy or
clinical benefit. The direction of an interaction also does not automatically
mean that a treatment is beneficial or harmful.

## Quick start: raw pseudobulk matrices

This small example runs without downloading study data. The data are simulated
to demonstrate the API, not to assess statistical power or calibration.

### 1. Prepare counts and sample metadata

`counts` must be a **raw integer gene-by-sample matrix**, with unique gene and
sample names. `samples` has one row per biological sample, and its IDs must
match the count columns exactly. For real data, record the cell count for
that cell type and all available subject, pairing and batch information.

```r
library(scFactorial)

set.seed(20261016)
group <- rep(0:3, each = 3)
samples <- data.frame(
  sample_id = paste0("sample", seq_along(group)),
  factor_A = group %% 2L,
  factor_B = group %/% 2L,
  subject_id = paste0("simulated_animal", seq_along(group)),
  n_cells = 100L
)

counts <- matrix(
  rnbinom(300 * nrow(samples), mu = 100, size = 5),
  nrow = 300,
  dimnames = list(paste0("gene", 1:300), samples$sample_id)
)

# For real data, replace this with evidence from experiment records.
independence_source <- "Simulation with distinct independent animals"
```

Do not supply normalized expression, log counts or an integrated Seurat assay
as raw counts. For multiple cell types, supply matching named lists of count
matrices and sample tables to `pseudobulk_from_matrix()`.

### 2. Audit and construct the pseudobulk object

```r
audit <- audit_sample_design(
  samples,
  celltype = "Macrophage",
  independent_samples = TRUE,
  independence_source = independence_source,
  verbose = FALSE
)

as.data.frame(audit)
get_qc(audit)
stopifnot(audit$audit_status == "PASS")

pb <- pseudobulk_from_matrix(
  counts, samples,
  celltype = "Macrophage",
  independent_samples = TRUE,
  independence_source = independence_source,
  verbose = FALSE
)

pb$design_audit
pb$sample_qc
```

By default, known cell counts are filtered at 50 cells per sample, followed
by a replication check within each cell type. At least three eligible samples
in every group are needed for PASS. Two per group below the PASS threshold
is EXPLORATORY and requires explicit admission; fewer than two, a missing
group or a nonestimable model is STOP. These are inclusion rules, not power
guarantees. Unique subject IDs alone do not prove independence.

The current audited model supports independent samples without batch or
covariate adjustment. Repeated subjects/pairs, shared controls, repeated
measurements and multiple batches are unsupported. Missing batch or cell-count
information is reported as unassessed; keep known design fields in the input.

### 3. Fit gene interactions

Choose either engine, or fit both for a software comparison:

```r
edge <- fit_interaction(pb, method = "edgeR", verbose = FALSE)
wald <- fit_interaction(pb, method = "DESeq2", verbose = FALSE)

result_status(edge)
result_status(wald)
wald$failures

interaction <- get_effects(wald, effect = "interaction")$Macrophage
head(interaction[, c(
  "gene", "log2_fold_change", "standard_error",
  "statistic", "p_value", "fdr", "model_status"
)])
```

edgeR preserves native logFC, quasi-likelihood F, P and BH FDR; its SE/CI
fields remain `NA`. DESeq2 retains unshrunk log2 fold changes and matching
native Wald SE and statistics. Inspect model diagnostics and missing values
before interpreting individual genes. FDR is assessed within cell type and
effect, rather than across every analysis in a project.

### 4. Score and analyze gene programs

Provide a named list of gene sets with identifiers matching the count matrix.
For real analyses, use species-appropriate sets and a predefined cell-type
scope. These six synthetic sets only illustrate the calls:

```r
gene_sets <- setNames(
  lapply(0:5, function(i) paste0("gene", i * 30 + 1:30)),
  paste0("program", 1:6)
)

scores <- score_programs(
  pb, gene_sets,
  method = "GSVA",  # Alternatively, use "ssGSEA".
  min_genes = 5L,
  min_coverage = 0.5,
  verbose = FALSE
)

program_fit <- fit_program_interaction(
  scores, inference_scale = "raw", verbose = FALSE
)

scores$coverage
head(get_program_effects(program_fit))
```

Count input is filtered and TMM-normalized to log-CPM before scoring.
The program interaction is `Combination - ConditionA - ConditionB + Control`
on continuous scores. SE is extracted from the limma model. Choose `"raw"`
or `"z"` explicitly: they have different units and must not be pooled together.
Inspect the `engine` column; very small numbers of estimable programs use an
unmoderated linear fit rather than empirical Bayes moderation.

### 5. Inspect and save results

```r
result_messages(wald)
get_qc(pb)
result_status(program_fit)
program_fit$failures

# Trusted local persistence; choose your own output path for a real analysis.
result_file <- tempfile(fileext = ".rds")
save_scfactorial(wald, result_file)
restored <- read_scfactorial(result_file)
```

Object statuses `PASS`/`PARTIAL`/`FAIL` describe processing success. Audit and
model labels `PASS`/`EXPLORATORY`/`STOP` describe design admission. Preserve
both, retain warnings and failure tables, and do not interpret an empty result
as evidence of no interaction. Export effect tables as TSV/CSV alongside input
hashes, parameters and `sessionInfo()` for reproducibility.

## Starting from Seurat

A Seurat object needs biological sample, condition and cell-type metadata,
plus a raw RNA count layer. For example:

```r
# Your own Seurat object; metadata columns: sample, treatment, celltype.
seu <- readRDS("seurat.rds")

design <- check_design(
  seu,
  sample_col = "sample",
  condition_col = "treatment",
  celltype_col = "celltype",
  condition_map = c(
    untreated = "Control", icb = "ConditionA",
    partner = "ConditionB", combination = "Combination"
  )
)
stopifnot(result_status(design) == "PASS")

aggregated <- make_pseudobulk(seu, design, assay = "RNA")
get_qc(aggregated)
celltype_counts <- get_counts(aggregated)
```

For audited inference, combine each retained count matrix with a sample table
from experiment records, including that cell type's counts from
`aggregated$sample_qc`, and use `pseudobulk_from_matrix()` as above.
`check_design()` and the Seurat convenience pipeline do not perform the full
independence audit or automatically transfer all subject/batch information.
If Seurat v5 contains split count layers, join them first and verify that the
raw layer contains the intended cells.

The [getting-started tutorial](vignettes/getting-started.Rmd) provides the
complete runnable Seurat-to-audited-matrix example.

## Tutorials and real data

| Resource | What you will find |
|---|---|
| [Getting started](vignettes/getting-started.Rmd) | Installation, runnable Seurat and matrix examples, both engines, programs and interpretation |
| [Matrix input](vignettes/matrix-input.Rmd) | Input validation, per-cell-type eligibility and audit states |
| [Program analysis](vignettes/program-analysis.Rmd) | GSVA/ssGSEA, limma effects and program Meta |
| [API and integration contract](vignettes/api-contract.Rmd) | Public calls, result objects, errors and integration conventions |
| [Real-data example](REAL_DATA_EXAMPLE.md) | Portable GSE217160 text inputs, run commands and expected outputs |
| [Optional historical workflow](vignettes/complete-workflow.Rmd) | Enrichment and drug-repositioning examples |

When installed with built vignettes, open the beginner tutorial with:

```r
vignette("getting-started", package = "scFactorial")
```

The separate GSE217160 example uses 16 samples, original Macrophages labels
and a 50-cell threshold. Its reviewed regression run reproduced 13,209 gene
results per engine and 228 GSVA/limma program interactions, passing 40 checks.
This is implementation-consistency evidence, not independent biological
validation. The large example files are supplied separately from the R package;
see [REAL_DATA_EXAMPLE.md](REAL_DATA_EXAMPLE.md) for availability and layout.

For advanced Meta-analysis, use comparable tissues, annotations, thresholds
and protocols. Gene Meta requires qualified unshrunk DESeq2 effects and their
matching Wald SE without significance prefiltering; edgeR QL results cannot
supply gene Meta precision. Program Meta keeps scoring methods and raw/z scales
separate. Neither Meta API automatically runs leave-one-study-out refits.

## Help, citation and license

Use `?fit_interaction`, `?audit_sample_design` and the linked tutorials for
function details. Report problems at
[GitHub Issues](https://github.com/gjs0948/scFactorial/issues), including a
minimal reproducible example, package version and `sessionInfo()`.
See [NEWS.md](NEWS.md) for changes.

For citation, run `citation("scFactorial")` and record the exact package
version and source revision used in your analysis.

Maintainer: gaojs <gjs652564675@163.com>. Released under the MIT license;
see [LICENSE](LICENSE).
