source("R/common.R")
source("R/mediation_helpers.R")

args <- commandArgs(trailingOnly = TRUE)
if (any(!args %in% "--ckb-only")) stop("Usage: Rscript R/12_CpG_exploratory_mediation.R [--ckb-only]")

if (!"--ckb-only" %in% args) {
  mortality <- result("cpg_mortality_dftj_primary.csv", c("Outcome", "CpG", "P"))
  eligible <- mortality[which(mortality$P < 0.05), , drop = FALSE]
  if (!nrow(eligible)) stop("No DFTJ CpGs passed the nominal primary mortality screen.")
  dftj <- add_methylation(cohort("DFTJ", c("HLS", "followup", dftj_events, primary_adjust),
                                    unique(eligible$CpG)))
  dftj_results <- lapply(seq_len(nrow(eligible)), function(i) {
    cbind(Cohort = "DFTJ", mediation_fit(dftj, eligible$CpG[i], eligible$Outcome[i],
                                        primary_adjust, primary_adjust))
  })
  dftj_results <- fdr_by(do.call(rbind, dftj_results), "Indirect_P", "Outcome", "Indirect_FDR")
  save_table(dftj_results, "cpg_mediation_dftj.csv")
}

# Table S23 uses the seven archived CpGs, CHD mortality, Cox pair strata
# and participant-level bootstrap. Keep the archived complete-case definition.
cpgs <- read_table("model/published_mortality_mediation_panel.csv", "CpG")$CpG
ckb_required <- c("HLS", "followup", ckb_cpg_mediation_event,
                  ckb_cpg_mediation_adjust, "pair_id")
ckb <- add_methylation(cohort("CKB", ckb_required, cpgs))
ckb_results <- lapply(cpgs, function(probe) {
  cbind(Cohort = "CKB", mediation_fit(
    ckb, probe, ckb_cpg_mediation_event, ckb_cpg_mediation_adjust, ckb_cpg_mediation_adjust,
    pair_strata = TRUE, bootstrap_unit = "participant", complete_draws_only = TRUE
  ))
})
save_table(fdr_by(do.call(rbind, ckb_results), "Indirect_P", "Outcome", "Indirect_FDR"),
           "cpg_mediation_ckb.csv")
