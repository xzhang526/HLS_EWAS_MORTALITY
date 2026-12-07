source("R/common.R")
source("R/ewas_helpers.R")

dftj <- cohort("DFTJ", c("HLS", core), autosomal = TRUE)
dftj_ewas <- fit_ewas(dftj, "HLS", core)
check_ewas_scope(dftj_ewas, dftj_reported_probes, "DFTJ")
dftj_ewas$Bonferroni_P <- 0.05 / nrow(dftj_ewas)
dftj_ewas$Discovery <- is.finite(dftj_ewas$P) & dftj_ewas$P < dftj_ewas$Bonferroni_P
paper_count(sum(dftj_ewas$Discovery), reference_counts[["discovered"]], "DFTJ discovery CpGs")
save_table(dftj_ewas, "ewas_dftj.csv")
