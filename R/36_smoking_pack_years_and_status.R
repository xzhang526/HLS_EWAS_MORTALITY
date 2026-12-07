source("R/common.R")
source("R/auxiliary_regression.R")

probes <- read_table("model/published_cpg_panel.csv", "CpG")$CpG
require_keys(probes, "Published CpG panel for Tables S34 and S35")
other <- setdiff(lifestyle, "Smoking")
d <- add_score(add_methylation(cohort("DFTJ", c(primary_adjust, other, "pack_years_raw",
                                               "smoking_status"), probes)), "DFTJ")
d$Status <- factor(d$smoking_status, levels = c("Never", "Former", "Current"))
status <- do.call(rbind, lapply(probes, function(probe) {
  fit <- lm_terms(d, probe, c("Status", other, primary_adjust), c("StatusFormer", "StatusCurrent"))
  cbind(CpG = probe, fit, Former_abs_smaller =
          if (all(is.finite(fit$Estimate))) abs(fit$Estimate[1]) < abs(fit$Estimate[2]) else NA)
}))
save_table(status, "dftj_cpg_by_smoking_status.csv")

pack <- d[which(d$Status == "Never" |
                  (d$Status == "Current" & is.finite(d$pack_years_raw) & d$pack_years_raw >= 0)), ]
pack_levels <- c("0-<10", "10-<20", "20-<30", "30-<40", "40-<50", ">=50")
pack$Pack_group <- cut(pack$pack_years_raw, c(0, 10, 20, 30, 40, 50, Inf), pack_levels, right = FALSE)
pack$Pack_group <- factor(ifelse(pack$Status == "Never", "Never", as.character(pack$Pack_group)),
                          levels = c("Never", pack_levels))
current <- pack[which(pack$Status == "Current"), , drop = FALSE]
# Table S34 reports the HLS_MS_z estimates for its HLS_MS row.
markers <- c(probes, "HLS_MS", "HLS_MS_z")
fits <- lapply(markers, function(marker) {
  category <- lm_terms(pack, marker, c("Pack_group", primary_adjust),
                       paste0("Pack_group", pack_levels), normal_ci = TRUE)
  trend <- lm_terms(current, marker, c("pack_years_raw", primary_adjust), "pack_years_raw", normal_ci = TRUE)
  rbind(cbind(Marker = marker, Contrast = pack_levels, category),
        cbind(Marker = marker, Contrast = "Per pack-year", trend))
})
save_table(cpg_only_fdr(do.call(rbind, fits), probes, "Marker", "Contrast"),
           "dftj_smoking_pack_years.csv")
