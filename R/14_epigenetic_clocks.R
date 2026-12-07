source("R/common.R")
source("R/mediation_helpers.R")

clocks <- c("HorvathAA", "HannumAA", "GrimAA", "PhenoAA", "DunedinPACE", "DNAm_MS")
d <- add_hls_groups(add_score(cohort("DFTJ", c("HLS", "followup", dftj_events,
                                               primary_adjust, lifestyle, clocks))$d, "DFTJ"))
d[clocks] <- lapply(d[clocks], function(x) as.numeric(scale(x)))
markers <- c(clocks, "HLS_MS_z")

hls <- lapply(markers, function(marker) {
  formula <- reformulate(c("HLS_category", primary_adjust), marker)
  fit <- lm(formula, data = d)
  s <- coef(summary(fit))
  contrasts <- grep("^HLS_category", rownames(s), value = TRUE)
  ci <- confint(fit, contrasts)
  data.frame(Marker = marker, HLS_category = sub("^HLS_category", "", contrasts),
             N = nobs(fit), Estimate = s[contrasts, 1], Lower95 = ci[, 1],
             Upper95 = ci[, 2], P = s[contrasts, 4], row.names = NULL)
})
save_table(do.call(rbind, hls), "epigenetic_clocks_hls_categories.csv")
component <- lapply(markers, function(marker) {
  fit <- lm(reformulate(c(lifestyle, primary_adjust), marker), data = d)
  s <- coef(summary(fit))
  i <- match(lifestyle, rownames(s))
  intervals <- confint(fit)
  ci <- intervals[match(lifestyle, rownames(intervals)), , drop = FALSE]
  data.frame(Marker = marker, Component = lifestyle, N = nobs(fit), Estimate = s[i, 1],
             Lower95 = ci[, 1], Upper95 = ci[, 2], P = s[i, 4], row.names = NULL)
})
save_table(do.call(rbind, component), "epigenetic_clocks_lifestyle_components.csv")
for (model in c("primary", "pack_years")) {
  if (model == "pack_years" && !"pack_years" %in% names(d)) next
  adjustment <- c(primary_adjust, if (model == "pack_years") "pack_years")
  mortality <- cpG_cox_grid(d, dftj_events, markers, adjustment, "DFTJ", model)
  names(mortality)[names(mortality) == "CpG"] <- "Marker"
  save_table(mortality, paste0("epigenetic_clocks_mortality_", model, ".csv"))
}
mediation <- lapply(dftj_events, function(event) {
  do.call(rbind, lapply(markers, function(marker) {
    mediation_fit(d, marker, event, primary_adjust, primary_adjust)
  }))
})
save_table(fdr_by(do.call(rbind, mediation), "Indirect_P", "Outcome", "Indirect_FDR"),
           "epigenetic_clocks_mediation.csv")
