source("R/common.R")
source("R/auxiliary_regression.R")

probes <- replicated_probes()
adjust <- c(primary_adjust, "pack_years_raw")
d <- add_score(add_methylation(cohort("DFTJ", c(adjust, "quit_years", "smoking_status",
                                               "followup", "death_all"), probes)), "DFTJ")
markers <- c(probes, "HLS_MS", "HLS_MS_z")
d <- d[which(d$smoking_status == "Never" |
               (d$smoking_status == "Former" & is.finite(d$quit_years) & d$quit_years >= 0)), ]
d$Former <- as.integer(d$smoking_status == "Former")
d$pack_years_raw[d$Former == 0L] <- 0
d$Quit_5y <- d$quit_years / 5
early <- !is.na(d$death_all) & !is.na(d$followup) & d$death_all == 1L & d$followup <= 1
scenarios <- list(
  S31 = list(rows = rep(TRUE, nrow(d)), first = 0),
  S32 = list(rows = !early, first = 0),
  S33 = list(rows = d$Former == 0L | d$quit_years >= 1, first = 1)
)
results <- lapply(names(scenarios), function(scenario) {
  setting <- scenarios[[scenario]]
  sample <- d[which(setting$rows), , drop = FALSE]
  groups <- c(paste0(setting$first, "-<5"), "5-<10", "10-<15", "15-<20", "20-<30", ">=30")
  sample$Group <- cut(sample$quit_years, c(setting$first, 5, 10, 15, 20, 30, Inf),
                      labels = groups, right = FALSE)
  do.call(rbind, lapply(markers, function(marker) {
    categorical <- lapply(groups, function(group) {
      subset <- sample[which(sample$Former == 0L | sample$Group == group), , drop = FALSE]
      fit <- lm_terms(subset, marker, c("Former", adjust), "Former", normal_ci = TRUE)
      cbind(Table = scenario, Marker = marker, Contrast = group, fit)
    })
    former <- sample[which(sample$Former == 1L), , drop = FALSE]
    trend <- lm_terms(former, marker, c("Quit_5y", adjust), "Quit_5y", normal_ci = TRUE)
    rbind(do.call(rbind, categorical), cbind(Table = scenario, Marker = marker,
                                           Contrast = "Per 5 years", trend))
  }))
})
d <- do.call(rbind, results)
is_trend <- d$Contrast == "Per 5 years"
# Within each table, pool all six categorical contrasts and adjust the trends separately.
d$FDR <- NA_real_
d$FDR[!is_trend] <- cpg_only_fdr(d[!is_trend, ], probes, "Marker", "Table",
                                family_n = 6L * length(probes))$FDR
d$FDR[is_trend] <- cpg_only_fdr(d[is_trend, ], probes, "Marker", "Table")$FDR
save_table(d, "dftj_smoking_cessation.csv")
