testthat::test_that("legacy labels map to the canonical factorial design", {
  input <- c("control_1", "ICB_1", "drug_1", "comb_1")
  observed <- scFactorial:::.map_factorial_treatment(
    input,
    treatment_map = NULL,
    treatment_patterns = c(
      Control = "^control",
      ICB = "^ICB",
      Partner = "^drug",
      Combination = "^comb"
    )
  )
  testthat::expect_identical(observed, scFactorial:::.scf_treatment_levels)
})

testthat::test_that("unmapped treatments fail with their values", {
  testthat::expect_error(
    scFactorial:::.map_factorial_treatment(
      c("Control", "unknown"),
      treatment_map = NULL,
      treatment_patterns = NULL
    ),
    "unknown"
  )
})
