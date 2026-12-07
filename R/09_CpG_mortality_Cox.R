source("R/common.R")
source("R/survival_helpers.R")

probes <- replicated_probes()
dftj <- add_methylation(cohort("DFTJ", c("followup", dftj_events, primary_adjust), probes))
early_death_excluded <- function(data, years) {
  early <- !is.na(data$death_all) & !is.na(data$followup) &
    data$death_all == 1L & data$followup <= years
  data[!early, , drop = FALSE]
}

base <- cpG_cox_grid(dftj, dftj_events, probes, base_adjust, "DFTJ", "Base")
primary <- cpG_cox_grid(dftj, dftj_events, probes, primary_adjust, "DFTJ", "Primary")
sensitivity <- list(
  cpG_cox_grid(early_death_excluded(dftj, 1), dftj_events, probes,
               primary_adjust, "DFTJ", "Exclude deaths within 1 year"),
  cpG_cox_grid(early_death_excluded(dftj, 2), dftj_events, probes,
               primary_adjust, "DFTJ", "Exclude deaths within 2 years")
)
if ("pack_years" %in% names(dftj)) {
  sensitivity$pack_years <- cpG_cox_grid(dftj, dftj_events, probes,
                                         c(primary_adjust, "pack_years"), "DFTJ", "Pack-years")
}
save_table(base, "cpg_mortality_dftj_base.csv")
save_table(primary, "cpg_mortality_dftj_primary.csv")
save_table(do.call(rbind, sensitivity), "cpg_mortality_dftj_sensitivity.csv")

ckb <- add_methylation(cohort("CKB", c("followup", "pair_id", ckb_cpg_mortality_event,
                                      ckb_cox_adjust), probes))
ckb_result <- cpG_cox_grid(ckb, ckb_cpg_mortality_event, probes, ckb_cox_adjust,
                          "CKB", "Pair-stratified", TRUE)
save_table(ckb_result, "cpg_mortality_ckb.csv")

# Tables S15–S16 compare DFTJ all-cause mortality with CKB CHD mortality.
selected <- primary[primary$Outcome == "death_all" & !is.na(primary$FDR) & primary$FDR < 0.05, ]
reference <- read_table("model/published_mortality_mediation_panel.csv", "CpG")$CpG
i <- match(probes, ckb_result$CpG)
j <- match(probes, selected$CpG)
concordant <- !is.na(j) & !is.na(ckb_result$P[i]) & ckb_result$P[i] < 0.05 &
  sign(log(selected$HR[j])) == sign(log(ckb_result$HR[i]))
replication <- data.frame(CpG = probes, CKB_Outcome = ckb_cpg_mortality_event,
                          DFTJ_FDR_screen = !is.na(j), DFTJ_HR = selected$HR[j],
                          CKB_HR = ckb_result$HR[i], CKB_P = ckb_result$P[i],
                          Concordant_nominal = concordant, Table_S23_CpG = probes %in% reference)
save_table(replication, "cpg_mortality_cross_cohort.csv")
