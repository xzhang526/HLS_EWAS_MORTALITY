source("R/common.R")
source("R/ewas_helpers.R")

# Inputs for optional recodings are defined in README.md and Supplementary Methods.
reference <- result("ewas_dftj.csv", c("CpG", "P", "Estimate"))
replicated <- replicated_probes()
dftj <- cohort("DFTJ", c("HLS", core, lifestyle, "smoking_status"), autosomal = TRUE)
d <- dftj$d
non_smoking <- setdiff(lifestyle, "Smoking")
d$HLS4 <- rowSums(d[non_smoking])
d$HLS_no_bodyshape <- rowSums(d[setdiff(lifestyle, "Bodyshape")])
dftj$d <- d
never <- d$smoking_status == "Never"
both <- rep(TRUE, nrow(d))
diet <- c("meat_ge5", "fish_ge5", "vegetables_ge5", "fruit_ge5")
analyses <- list(
  no_smoking_adjusted = list("HLS4", c(core, "smoking_status"), both),
  never_smokers = list("HLS4", core, never),
  men = list("HLS", setdiff(core, "sex"), d$sex == "Male"),
  women = list("HLS", setdiff(core, "sex"), d$sex == "Female"),
  no_bodyshape = list("HLS_no_bodyshape", core, both)
)
if ("quit_smoking_illness" %in% names(d)) {
  analyses$exclude_illness_quitters <- list("HLS", core, d$quit_smoking_illness == 0)
}
if ("former_drinker" %in% names(d)) {
  analyses$exclude_former_drinkers <- list("HLS", core, d$former_drinker == 0)
}
if ("alcohol_moderate_healthy" %in% names(d)) {
  dftj$d$HLS_moderate <- rowSums(d[setdiff(lifestyle, "Alcohol")]) + d$alcohol_moderate_healthy
  analyses$moderate_drinking_healthy <- list("HLS_moderate", core, both)
}
if (all(diet %in% names(d))) analyses$diet_adjusted <- list("HLS", c(core, diet), both)

comparisons <- list()
for (name in names(analyses)) {
  spec <- analyses[[name]]
  keep <- which(spec[[3]])
  if (!length(keep)) {
    warning("No eligible rows for ", name, call. = FALSE)
    next
  }
  fit <- fit_ewas(dftj, spec[[1]], spec[[2]], participant_rows = keep)
  save_table(fit, paste0("ewas_sensitivity_", name, ".csv"))
  comparisons[[name]] <- rbind(
    cbind(Comparison = name, Scope = "Tested in both models", compare_ewas(reference, fit)),
    cbind(Comparison = name, Scope = "Replicated CpGs", compare_ewas(reference, fit, replicated))
  )
}
men_path <- file.path(output_dir, "ewas_sensitivity_men.csv")
women_path <- file.path(output_dir, "ewas_sensitivity_women.csv")
if (all(c("men", "women") %in% names(comparisons))) {
  men <- read_table(men_path)
  women <- read_table(women_path)
  comparisons$men_women <- rbind(
    cbind(Comparison = "Men versus women", Scope = "Tested in both models", compare_ewas(men, women)),
    cbind(Comparison = "Men versus women", Scope = "Replicated CpGs", compare_ewas(men, women, replicated))
  )
}
save_table(do.call(rbind, comparisons), "ewas_sensitivity_correlations.csv")

# Table S11. The DFTJ follow-up model also adjusts for education and occupation.
four_component <- lapply(c("DFTJ", "CKB"), function(label) {
  adj <- c(core, "smoking_status", if (label == "DFTJ") social else "region")
  x <- cohort(label, c(adj, non_smoking), probes = replicated)
  x$d$HLS4 <- rowSums(x$d[non_smoking])
  cbind(Cohort = label, fit_ewas(x, "HLS4", adj))
})
four <- fdr_by(do.call(rbind, four_component), "P", "Cohort", family_n = length(replicated))
f_d <- four[four$Cohort == "DFTJ", ]
f_c <- four[four$Cohort == "CKB", ]
i <- match(f_d$CpG, f_c$CpG)
concordant <- f_d$CpG[which(f_d$FDR < 0.05 & f_c$P[i] < 0.05 & f_d$Estimate * f_c$Estimate[i] > 0)]
four$Cross_cohort_concordant <- four$CpG %in% concordant
save_table(four, "ewas_four_component_replicated.csv")
