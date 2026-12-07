source("R/common.R")
source("R/survival_helpers.R")

dftj <- add_score(cohort("DFTJ", c("followup", dftj_events, primary_adjust))$d, "DFTJ")
ckb <- add_score(cohort("CKB", c("followup", "pair_id", ckb_score_mortality_event,
                                  ckb_cox_adjust))$d, "CKB")

fit_score <- function(d, event, adjustment, label, model_name, pair_strata = FALSE) {
  fit <- fit_cox(d, event, c("HLS_MS_z", adjustment), pair_strata)
  cbind(Cohort = label, Outcome = event, Model = model_name, cox_rows(fit, "HLS_MS_z"))
}
primary <- rbind(
  do.call(rbind, lapply(dftj_events, function(e) fit_score(dftj, e, primary_adjust, "DFTJ", "Primary"))),
  fit_score(ckb, ckb_score_mortality_event, ckb_cox_adjust, "CKB", "Primary", TRUE)
)
# Table S17 reports a single BH family for its four HLS_MS contrasts.
primary$FDR <- p.adjust(primary$P, method = "BH", n = nrow(primary))
save_table(primary, "hls_ms_mortality_primary.csv")
if ("pack_years" %in% names(dftj)) {
  packed <- lapply(dftj_events, function(e) fit_score(dftj, e, c(primary_adjust, "pack_years"),
                                                     "DFTJ", "Pack-years"))
  save_table(do.call(rbind, packed), "hls_ms_mortality_pack_years.csv")
}
