source("R/common.R")
source("R/auxiliary_regression.R")

screen <- result("lifestyle_components_full.csv", c("CpG", "Component", "P"))
probes <- replicated_probes()
d <- add_score(add_methylation(cohort("DFTJ", c(primary_adjust, lifestyle), probes)), "DFTJ")
others <- setdiff(lifestyle, "Smoking")
by_component <- split(screen, screen$Component)
fits <- lapply(others, function(component) {
  smoking <- by_component$Smoking
  alternate <- by_component[[component]]
  screening <- data.frame(CpG = probes, P_smoking_screen = smoking$P[match(probes, smoking$CpG)],
                          P_lifestyle_screen = alternate$P[match(probes, alternate$CpG)])
  keep <- which(screening$P_smoking_screen < .05 & screening$P_lifestyle_screen < .05)
  selected <- screening[keep, , drop = FALSE]
  if (!nrow(selected)) return(NULL)
  terms <- c(paste("Smoking *", component), setdiff(others, component), primary_adjust)
  out <- do.call(rbind, lapply(selected$CpG, function(probe) {
    lm_terms(d, probe, terms, paste("Smoking", component, sep = ":"))
  }))
  cbind(Component = component, selected, out, FDR = p.adjust(out$P, method = "BH"))
})
out <- do.call(rbind, fits)
if (is.null(out)) {
  message("No CpG passed the two-component screen.")
} else {
  save_table(out, "dftj_cpg_smoking_interactions.csv")
}

score <- lapply(others, function(component) {
  terms <- c(paste("Smoking *", component), setdiff(others, component), primary_adjust)
  cbind(Component = component, lm_terms(d, "HLS_MS", terms, paste("Smoking", component, sep = ":")))
})
score <- do.call(rbind, score)
score$FDR <- p.adjust(score$P, method = "BH")
save_table(score, "dftj_hls_ms_smoking_interactions.csv")
