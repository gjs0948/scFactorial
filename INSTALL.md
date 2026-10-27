# Install scFactorial 0.2.3 (release candidate)

No public download channel has yet been verified. Obtain the reviewed
`scFactorial_0.2.3.tar.gz` and its SHA256 manifest from the release delivery.
Check `sha256sum scFactorial_0.2.3.tar.gz` against that manifest. Do not use
the version number alone to identify a source snapshot.

## R and dependencies

DESCRIPTION declares R >= 4.3.0 and GSVA >= 2.0.0. Use a matched R and
Bioconductor release that supplies GSVA >= 2.0.0; the declared R floor alone
does not guarantee that a suitable GSVA binary is available. The recorded
validation environment uses R 4.5.3 on Linux. Source installation may require
compiler and system libraries for Bioconductor dependencies.

Required Imports are BiocParallel, DESeq2, dplyr, edgeR, fgsea, GSVA, limma,
Matrix, methods, metafor, SeuratObject, speckle, statmod, stats and utils.
All Imports are required at installation, even if a particular analysis does
not call them. Asgard and Seurat are optional Suggests; core gene/program
analysis does not require them. SeuratObject provides the minimal Seurat
object functionality used in the beginner example. knitr/rmarkdown are needed
to build vignettes; testthat is needed to run tests; pkgdown is for docs sites.
The package does not distribute gene-set databases or drug-reference files.

In a fresh R session, create an isolated library and install dependencies:

```r
lib <- file.path(getwd(), "scfactorial-library")
dir.create(lib, showWarnings = FALSE)
.libPaths(c(normalizePath(lib), .libPaths()))
options(repos = c(CRAN = "https://cloud.r-project.org"))
install.packages("BiocManager", lib = lib)
BiocManager::install(c(
  "BiocParallel", "DESeq2", "dplyr", "edgeR", "fgsea", "GSVA", "limma",
  "Matrix", "metafor", "SeuratObject", "speckle", "statmod"
), lib = lib, update = FALSE, ask = FALSE)
stopifnot(packageVersion("GSVA") >= "2.0.0")
BiocManager::valid()
install.packages("scFactorial_0.2.3.tar.gz", lib = lib,
  repos = NULL, type = "source")
library(scFactorial, lib.loc = lib)
stopifnot(as.character(packageVersion("scFactorial")) == "0.2.3")
vignette("getting-started", package = "scFactorial")
sessionInfo()
```

This is an installation recipe, not evidence of a completed clean-environment
rebuild. An isolated scFactorial library sharing existing dependencies is also
not a clean environment. Use the delivery's environment inventory to compare
versions; it is a record rather than a verified cross-platform lockfile.

## Build and check a source tree

From the source tree, install knitr, rmarkdown and testthat into the active R
library before building. A working Pandoc installation is required for HTML
vignettes. Run from a new output directory to preserve previous logs:

```bash
R CMD build /path/to/scFactorial
R CMD INSTALL --library=/path/to/library scFactorial_0.2.3.tar.gz
R CMD check --no-manual scFactorial_0.2.3.tar.gz
```

`--no-manual` skips the PDF manual, not vignette construction. A full PDF
manual check needs a working LaTeX toolchain; record it separately. CRAN
`--as-cran` checks and CRAN/Bioconductor submission are distinct from a GitHub
source release. Existing checks do not establish repository acceptance.
