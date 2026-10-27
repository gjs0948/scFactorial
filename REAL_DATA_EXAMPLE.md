# Portable GSE217160 text-input example

The release delivery includes a separate `example/` directory. Keep that
directory intact when copying it to another machine. Large study and result
files are not included in the installed R package.

The example reuses the reviewed 2026-10-26 original-label export:
GSE217160, Tumor, `ImmGenData_labels_major = Macrophages`, at least 50 cells
per sample, four independent biological samples per group (16 samples).
The source data and historical references are unchanged; the reproduction
script is pinned to the 0.2.3 candidate archive in the delivery.

## Files

| Path within example/ | Meaning |
|---|---|
| `inputs/counts.tsv.gz` | `gene` followed by 16 sample columns; 24,193 raw integer count rows |
| `inputs/sample_metadata.tsv` | `sample_id`, binary `factor_A`/`factor_B`, `n_cells` |
| `inputs/DESIGN_AND_SCOPE.txt` | Independence source, scope and unknown covariates |
| `inputs/applicable_mouse_programs.tsv` | 311 predefined applicable mouse programs; semicolon-separated genes and provenance |
| `reference/` | Historical gene effects, program effects, scores and coverage for software regression |
| `environment/` | Recorded R package inventory and conda snapshot |
| `reproduce.R` | Installed-package public API calls and 40 verification checks |
| `software/` | Candidate source archive and its SHA256 |

## Run from the copied directory

Install the dependencies using `INSTALL.md`, then use your R and Rscript on
PATH. All paths below are relative or user-selected, not project paths:

```bash
cd example
mkdir -p library
R CMD INSTALL --library=library software/scFactorial_0.2.3.tar.gz
Rscript reproduce.R --library=library --output=rerun_results
```

Choose a new output directory if it already contains files. The script
refuses to overwrite earlier results. No original Seurat/model RDS, project
`source()`, pkgload or network access is needed for the analysis.

Expected results with the recorded dependencies:

- `run_status.tsv`: COMPLETE, 40 checks passed and zero failed.
- `design_audit.tsv` and `design_checks.tsv`: PASS, four samples per group;
  batch remains unassessed, not adjusted.
- `edgeR_interaction.tsv` and `DESeq2_interaction.tsv`: 13,209 genes each;
  edgeR SE/CI remain NA, DESeq2 uses unshrunk matching Wald precision.
- `DESeq2_gene_convergence.tsv`: convergence flags retained for interpretation.
- `program_interaction.tsv`: 228 GSVA/raw-score/limma program interactions.
- `observed_program_scores.tsv`: 3,648 sample/program rows.
- `program_coverage.tsv`: all 311 programs, including excluded programs.
- `validation.tsv`, `warnings.tsv`, parameters, session information and local
  result RDS: verification and provenance.

Comparisons use `all.equal` tolerance 1e-7 with missingness preserved, without
significance filtering. The program effects are also checked against a direct
factorial limma parameterization. Dependency changes may change numerical
results. Reproduction of historical results measures implementation consistency;
it is not independent biological validation, a power assessment or proof of
statistical calibration. No seven-study analysis is rerun.

The baseline 0.2.2.9000 archive had SHA256
`bb9b6fb2d03ac5b2399b869243e7288b24ac114b59181678bc6b001c8256ee0c`.
It predates author/path changes. Use the new delivery manifest for 0.2.3;
the old archive is retained in the prior materials and is not relabeled.
