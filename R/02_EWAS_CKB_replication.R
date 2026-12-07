source("R/common.R")
source("R/ewas_helpers.R")

dftj <- result("ewas_dftj.csv", c("CpG", "Discovery", "P", "Estimate", "SE"))
ckb <- cohort("CKB", c("HLS", core, "region"), autosomal = TRUE)
ckb_ewas <- fit_ewas(ckb, "HLS", c(core, "region"))
check_ewas_scope(ckb_ewas, ckb_reported_probes, "CKB")
save_table(ckb_ewas, "ewas_ckb.csv")

discovery <- dftj[which(dftj$Discovery), c("CpG", "CHR", "BP", "Gene", "Estimate", "SE", "P")]
names(discovery)[5:7] <- c("DFTJ_Estimate", "DFTJ_SE", "DFTJ_P")
i <- match(discovery$CpG, ckb_ewas$CpG)
discovery$CKB_Estimate <- ckb_ewas$Estimate[i]
discovery$CKB_SE <- ckb_ewas$SE[i]
discovery$CKB_P <- ckb_ewas$P[i]
tested <- is.finite(discovery$CKB_P)
discovery$CKB_FDR <- rep(NA_real_, nrow(discovery))
discovery$CKB_FDR[tested] <- p.adjust(discovery$CKB_P[tested], method = "BH")
discovery$Concordant <- with(discovery, is.finite(CKB_Estimate) & DFTJ_Estimate * CKB_Estimate > 0)
discovery$Replicated <- with(discovery, tested & CKB_FDR < 0.05 & Concordant)
message("Discovery probes with a valid CKB test: ", sum(tested))
paper_count(sum(discovery$Replicated), reference_counts[["replicated"]], "CKB-replicated CpGs")
save_table(discovery, "ewas_replication.csv")
