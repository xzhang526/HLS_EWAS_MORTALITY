lm_terms <- function(data, outcome, terms, coefficients, normal_ci = FALSE) {
  formula <- reformulate(terms, outcome)
  variables <- all.vars(formula)
  require_columns(data, variables)
  rows <- complete.cases(data[variables])
  sample <- droplevels(data[rows, variables, drop = FALSE])
  res <- data.frame(Term = coefficients, N = nrow(sample), Estimate = NA_real_,
                    SE = NA_real_, Lower95 = NA_real_, Upper95 = NA_real_, P = NA_real_)
  if (nrow(sample) < 3L) return(res)
  # Constant nuisance categories have no estimable coefficient in this sample.
  constants <- names(sample)[vapply(sample, function(x) is.factor(x) && nlevels(x) < 2L, logical(1))]
  fit <- tryCatch(lm(reformulate(setdiff(terms, constants), outcome), data = sample),
                  error = function(e) NULL)
  if (is.null(fit) || df.residual(fit) < 1L) return(res)
  summary_table <- coef(summary(fit))
  s <- summary_table[match(coefficients, rownames(summary_table)), , drop = FALSE]
  multiplier <- if (normal_ci) qnorm(.975) else qt(.975, df.residual(fit))
  res$Estimate <- s[, 1]
  res$SE <- s[, 2]
  res$Lower95 <- res$Estimate - multiplier * res$SE
  res$Upper95 <- res$Estimate + multiplier * res$SE
  res$P <- s[, 4]
  res
}

cpg_only_fdr <- function(data, probes, marker, groups, p_col = "P", family_n = length(probes)) {
  keep <- which(data[[marker]] %in% probes)
  data$FDR <- rep(NA_real_, nrow(data))
  adjusted <- fdr_by(data[keep, , drop = FALSE], p_col, groups, family_n = family_n)
  data$FDR[keep] <- adjusted$FDR
  data
}
