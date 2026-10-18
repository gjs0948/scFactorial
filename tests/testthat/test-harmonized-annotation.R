annotation_script <- file.path("analysis", "harmonized_annotation.R")
if (!file.exists(annotation_script)) annotation_script <- file.path("..", "..", "analysis", "harmonized_annotation.R")
testthat::skip_if_not(file.exists(annotation_script), "Project-level analysis scripts are excluded from the installed package tarball")
source(annotation_script, local = TRUE)

testthat::test_that("T fine labels override safely and Treg has priority", {
  dictionary <- read_annotation_tsv(file.path(dirname(annotation_script), "..", "config", "annotation", "immgen_rule_dictionary.tsv"))
  md <- data.frame(ImmGenData_labels_major = c("T cells", "NKT", "T cells"),
    ImmGenData_labels_minor = c("T.Tregs", "T.4FP3+25+", "T.4Nve"),
    row.names = c("a", "b", "c"))
  inv <- inventory_immgen_labels(md, "study")
  mapping <- resolve_immgen_inventory(inv, dictionary)
  out <- apply_harmonized_annotation(md, mapping, "study")
  testthat::expect_identical(out$celltype_subtype_harmonized, c("Treg", "Treg", "CD4 T"))
  testthat::expect_identical(out$annotation_confidence[2L], "Moderate")
  testthat::expect_false(out$major_fine_concordant[2L])
  testthat::expect_identical(out$cell_barcode, rownames(md))
})

testthat::test_that("DC marker failures downgrade and macrophages never become M1/M2", {
  dictionary <- read_annotation_tsv(file.path(dirname(annotation_script), "..", "config", "annotation", "immgen_rule_dictionary.tsv"))
  md <- data.frame(ImmGenData_labels_major = c("DC", "Macrophages"),
    ImmGenData_labels_minor = c("DC.103+11B-", "DC.103-11B+24+"),
    row.names = c("a", "b"))
  mapping <- resolve_immgen_inventory(inventory_immgen_labels(md, "study"), dictionary)
  evidence <- data.frame(candidate_subtype = c("cDC1", "cDC2", "pDC"),
    marker_status = c("FAIL", "PASS", "PASS"))
  out <- apply_harmonized_annotation(md, mapping, "study", evidence)
  testthat::expect_identical(out$celltype_subtype_harmonized, c("DC", "Macrophage"))
  testthat::expect_false(any(grepl("M1|M2", out$celltype_subtype_harmonized)))
})

testthat::test_that("an unknown exact combination cannot silently join", {
  dictionary <- read_annotation_tsv(file.path(dirname(annotation_script), "..", "config", "annotation", "immgen_rule_dictionary.tsv"))
  md <- data.frame(ImmGenData_labels_major = "T cells",
    ImmGenData_labels_minor = "T.4Nve", row.names = "a")
  mapping <- resolve_immgen_inventory(inventory_immgen_labels(md, "study"), dictionary)
  md2 <- rbind(md, data.frame(ImmGenData_labels_major = "T cells",
    ImmGenData_labels_minor = "new fine", row.names = "b"))
  testthat::expect_error(apply_harmonized_annotation(md2, mapping, "study"), "exact inventory join")
})
