source("R/common.R")
required_packages("glmnet")

reference_probes <- read_table("model/published_cpg_panel.csv", "CpG")$CpG
probes <- replicated_probes()
if (!length(probes)) stop("No replicated CpGs were found.")
if (setequal(probes, reference_probes)) {
  probes <- reference_probes
} else {
  warning("The computed candidate panel differs from Table S4.", call. = FALSE)
}
x <- cohort("DFTJ", c("HLS", core), probes)
keep <- complete.cases(x$d[c("HLS", core)]) & colSums(!is.finite(x$m)) == 0
d <- droplevels(x$d[keep, , drop = FALSE])
if (nrow(d) < 10L || length(unique(d$HLS)) < 2L) stop("Need at least 10 eligible participants with variable HLS.")
m <- t(x$m[, keep, drop = FALSE])
adjust <- model.matrix(reformulate(core), d)[, -1, drop = FALSE]
design <- cbind(m, adjust)

set.seed(123)
fit <- glmnet::cv.glmnet(
  x = design, y = d$HLS, alpha = 1, family = "gaussian", nfolds = 10,
  standardize = TRUE, penalty.factor = c(rep(1, ncol(m)), rep(0, ncol(adjust)))
)
coefficients <- as.matrix(coef(fit, s = "lambda.min"))
weights <- data.frame(CpG = probes, Coefficient = coefficients[probes, 1])
weights <- weights[weights$Coefficient != 0, , drop = FALSE]
paper_count(nrow(weights), reference_counts[["weights"]], "Nonzero LASSO CpG coefficients")
save_table(weights, "hls_ms_refit_weights.csv")

archived <- read_table("model/published_hls_ms_weights.csv", c("CpG", "Coefficient"))
audit <- merge(archived, weights, by = "CpG", all = TRUE, suffixes = c("_Published", "_Refit"))
audit$Difference <- audit$Coefficient_Refit - audit$Coefficient_Published
save_table(audit, "hls_ms_weight_comparison.csv")
save_table(data.frame(N = nrow(d), Lambda_min = fit$lambda.min, Lambda_1se = fit$lambda.1se),
           "hls_ms_cv_summary.csv")
