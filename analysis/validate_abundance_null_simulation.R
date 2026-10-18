#!/usr/bin/env Rscript

# Vectorised 1000-null validation of the transformed-scale factorial design.
set.seed(20260912)
n_sim <- 1000L
n_per_group <- 5L
condition <- factor(rep(c("Control", "ICB", "Partner", "Combination"),
                        each = n_per_group),
                    levels = c("Control", "ICB", "Partner", "Combination"))
design <- model.matrix(~ 0 + condition)
colnames(design) <- levels(condition)
contrast <- matrix(c(1, -1, -1, 1), ncol = 1L,
                   dimnames = list(colnames(design), "interaction"))
total <- matrix(sample(500:1500, n_sim * length(condition), replace = TRUE), nrow = n_sim)
baseline <- runif(n_sim, 0.05, 0.45)
counts <- matrix(stats::rbinom(length(total), size = as.vector(total),
  prob = rep(baseline, length(condition))), nrow = n_sim)
transformed <- asin(sqrt(counts / total))
fit <- limma::lmFit(transformed, design)
fit <- limma::contrasts.fit(fit, contrast)
fit <- limma::eBayes(fit, robust = TRUE)
estimate <- as.numeric(fit$coefficients[, 1L])
se <- as.numeric(fit$stdev.unscaled[, 1L] * sqrt(fit$s2.post))
critical <- stats::qt(0.975, fit$df.total)
covered <- estimate - critical * se <= 0 & estimate + critical * se >= 0
summary <- data.frame(
  n_simulations = n_sim, nominal_alpha = 0.05,
  empirical_type1_error = mean(fit$p.value[, 1L] < 0.05),
  ci95_coverage = mean(covered), mean_interaction_effect = mean(estimate),
  seed = 20260912L, stringsAsFactors = FALSE)
dir.create("results/abundance_interaction_v1/diagnostics", recursive = TRUE,
           showWarnings = FALSE)
utils::write.table(summary,
  "results/abundance_interaction_v1/diagnostics/null_simulation_1000.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE)
print(summary)
