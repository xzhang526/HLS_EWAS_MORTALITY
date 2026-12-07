source("R/common.R")

cohorts <- c("DFTJ", "CKB")
summaries <- lapply(cohorts, function(label) {
  d <- add_score(cohort(label, "HLS")$d, label)
  d <- d[complete.cases(d[c("HLS", "HLS_MS")]), ]
  values <- split(d$HLS_MS, as.character(d$HLS))
  stats <- do.call(rbind, lapply(values, function(x) {
    box <- boxplot.stats(x)$stats
    data.frame(N = length(x), Mean = mean(x), SD = sd(x), Lower_whisker = box[1],
               Q1 = box[2], Median = box[3], Q3 = box[4], Upper_whisker = box[5])
  }))
  test <- cor.test(d$HLS_MS, d$HLS, method = "spearman", exact = FALSE)
  trend <- coef(summary(lm(HLS_MS ~ HLS, d)))["HLS", ]
  list(
    box = cbind(Cohort = label, HLS_group = names(values), stats),
    trend = data.frame(Cohort = label, N = nrow(d), Spearman_rho = unname(test$estimate),
                       Spearman_P = test$p.value, Trend_Estimate = trend[[1]], Trend_P = trend[[4]])
  )
})
save_table(do.call(rbind, lapply(summaries, "[[", "box")), "hls_ms_by_hls_category.csv")
save_table(do.call(rbind, lapply(summaries, "[[", "trend")), "hls_ms_by_hls_trend.csv")
