source("R/common.R")
source("R/survival_helpers.R")

adjust <- c("age", "sex", social, conditions)
d <- add_hls_groups(cohort("DFTJ", c("HLS", "followup", dftj_events, lifestyle, adjust))$d)
groups <- levels(d$HLS_category)

hls <- lapply(dftj_events, function(event) {
  fit <- fit_cox(d, event, c("HLS_category", adjust))
  estimates <- cox_rows(fit, paste0("HLS_category", groups[-1L]))
  tab <- rbind(data.frame(Term = "Reference", N = fit$n, Events = fit$nevent,
                          HR = 1, Lower95 = 1, Upper95 = 1, P = NA_real_,
                          PH_P = NA_real_, PH_global_P = NA_real_), estimates)
  tab$HLS_category <- groups
  tab$Cases <- vapply(groups, function(g) {
    sum(d[[event]][which(d$HLS_category == g & !is.na(d$followup))] == 1L, na.rm = TRUE)
  }, numeric(1))
  tab$Person_years <- vapply(groups, function(g) {
    sum(d$followup[which(d$HLS_category == g & !is.na(d[[event]]))], na.rm = TRUE)
  }, numeric(1))
  tab$Rate_per_1000_PY <- ifelse(tab$Person_years > 0, 1000 * tab$Cases / tab$Person_years, NA_real_)
  cbind(Outcome = event, tab)
})
save_table(do.call(rbind, hls), "hls_mortality_categories.csv")

trends <- lapply(dftj_events, function(event) {
  cbind(Outcome = event, rbind(
    cox_rows(fit_cox(d, event, c("HLS_category_ordinal", adjust)), "HLS_category_ordinal"),
    cox_rows(fit_cox(d, event, c("HLS", adjust)), "HLS")
  ))
})
save_table(do.call(rbind, trends), "hls_mortality_trend.csv")

components <- lapply(dftj_events, function(event) {
  cbind(Outcome = event, cox_rows(fit_cox(d, event, c(lifestyle, adjust)), lifestyle))
})
save_table(do.call(rbind, components), "lifestyle_component_mortality.csv")
