source("R/common.R")
required_packages("relaimpo")

probes <- replicated_probes()
d <- add_score(add_methylation(cohort("DFTJ", c(lifestyle, core), probes)), "DFTJ")
targets <- c(probes, "HLS_MS_z")
output <- lapply(targets, function(target) {
  variables <- c(target, core, lifestyle)
  model_data <- droplevels(d[complete.cases(d[variables]), variables, drop = FALSE])
  base <- lm(reformulate(core, target), data = model_data)
  full <- lm(reformulate(c(core, lifestyle), target), data = model_data)
  added_r2 <- summary(full)$r.squared - summary(base)$r.squared
  if (is.finite(added_r2) && added_r2 > 0) {
    lmg <- relaimpo::calc.relimp(full, type = "lmg", rela = TRUE, always = core)
    pct <- 100 * methods::slot(lmg, "lmg")[lifestyle]
  } else pct <- rep(NA_real_, length(lifestyle))
  data.frame(Target = target, Component = lifestyle, Contribution_pct = unname(pct),
             Added_R2 = added_r2, N = nrow(model_data))
})
save_table(do.call(rbind, output), "lifestyle_lmg.csv")
