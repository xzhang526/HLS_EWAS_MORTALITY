source("R/common.R")
source("R/mediation_helpers.R")

dftj <- add_score(cohort("DFTJ", c("HLS", "followup", dftj_events, primary_adjust))$d, "DFTJ")
ckb_required <- unique(c("HLS", "followup", ckb_score_mediation_event, ckb_mediator_adjust,
                         ckb_mediation_adjust, if (ckb_mediation_pair_strata ||
                                                    ckb_bootstrap_unit == "pair") "pair_id"))
ckb <- add_score(cohort("CKB", ckb_required)$d, "CKB")
scores <- lapply(dftj_events, function(event) {
  cbind(Cohort = "DFTJ", mediation_fit(dftj, "HLS_MS_z", event, primary_adjust, primary_adjust))
})
scores$ckb <- cbind(Cohort = "CKB", mediation_fit(ckb, "HLS_MS_z", ckb_score_mediation_event,
                                                ckb_mediator_adjust, ckb_mediation_adjust,
                                                ckb_mediation_pair_strata, ckb_bootstrap_unit))
save_table(do.call(rbind, scores), "hls_ms_mediation.csv")
