source("R/common.R")
source("R/auxiliary_regression.R")

medications <- list(Glu_13 = c("hypoglyc", "insulin"), HbA1c_13 = c("hypoglyc", "insulin"),
                    SBP_13 = "hypotens", DBP_13 = "hypotens",
                    CHOL_13 = "hypolipi", TG_13 = "hypolipi", HDL_13 = "hypolipi", LDLC_13 = "hypolipi")
traits <- names(medications)
probes <- replicated_probes()
required <- unique(c(base_adjust, traits, unlist(medications, use.names = FALSE)))
d <- add_score(add_methylation(cohort("DFTJ", required, probes)), "DFTJ")
for (v in unique(unlist(medications, use.names = FALSE))) d[[v]] <- factor(d[[v]])
d[traits] <- lapply(d[traits], function(x) {
  if (!is.numeric(x) || !is.finite(sd(x, na.rm = TRUE)) || sd(x, na.rm = TRUE) <= 0) {
    stop("Each cardiometabolic trait must be numeric and have nonzero variance.")
  }
  as.numeric(scale(x))
})
fits <- lapply(traits, function(trait) {
  do.call(rbind, lapply(c(probes, "HLS_MS", "HLS_MS_z"), function(exposure) {
    cbind(Trait = trait, Exposure = exposure,
          lm_terms(d, trait, c(exposure, base_adjust, medications[[trait]]), exposure))
  }))
})
out <- cpg_only_fdr(do.call(rbind, fits), probes, "Exposure", "Trait")
save_table(out, "dftj_cardiometabolic_associations.csv")
