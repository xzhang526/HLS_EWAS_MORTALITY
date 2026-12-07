source("R/common.R")

probes <- replicated_probes()
non_smoking <- setdiff(lifestyle, "Smoking")
d <- add_methylation(cohort("DFTJ", c(lifestyle, primary_adjust, never_component_adjust,
                                     "smoking_status"), probes))
model_components <- function(data, exposures, adjustment, subset_name) {
  fits <- lapply(probes, function(probe) {
    fit <- lm(reformulate(c(exposures, adjustment), probe), data = data)
    s <- coef(summary(fit))
    i <- match(exposures, rownames(s))
    data.frame(Subset = subset_name, CpG = probe, Component = exposures,
               Estimate = s[i, 1], SE = s[i, 2], P = s[i, 4], N = nobs(fit))
  })
  fdr_by(do.call(rbind, fits), "P", "Component", family_n = length(probes))
}
all <- model_components(d, lifestyle, primary_adjust, "DFTJ full sample")
never_data <- d[which(d$smoking_status == "Never"), , drop = FALSE]
paper_count(nrow(never_data), 2360L, "DFTJ never smokers")
never <- model_components(never_data, non_smoking, never_component_adjust, "DFTJ never smokers")
save_table(all, "lifestyle_components_full.csv")
save_table(never, "lifestyle_components_never.csv")
