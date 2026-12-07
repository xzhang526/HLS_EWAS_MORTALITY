required_packages("survival")
suppressPackageStartupMessages(library(survival))

cox_formula <- function(event, terms, pair_strata = FALSE) {
  reformulate(c(terms, if (pair_strata) "strata(pair_id)"),
              response = sprintf("Surv(followup, %s)", event))
}

fit_cox <- function(data, event, terms, pair_strata = FALSE) {
  f <- cox_formula(event, terms, pair_strata)
  require_columns(data, all.vars(f))
  coxph(f, data = data, ties = "efron", x = TRUE, model = TRUE)
}

cox_rows <- function(fit, terms) {
  s <- summary(fit)
  i <- match(terms, rownames(s$coefficients))
  ph <- tryCatch(cox.zph(fit)$table, error = function(e) NULL)
  ph_p <- if (is.null(ph)) rep(NA_real_, length(terms)) else ph[match(terms, rownames(ph)), "p"]
  ph_global <- if (is.null(ph) || !"GLOBAL" %in% rownames(ph)) NA_real_ else ph["GLOBAL", "p"]
  data.frame(Term = terms, N = fit$n, Events = fit$nevent,
             HR = s$conf.int[i, "exp(coef)"], Lower95 = s$conf.int[i, "lower .95"],
             Upper95 = s$conf.int[i, "upper .95"], P = s$coefficients[i, "Pr(>|z|)"],
             PH_P = ph_p, PH_global_P = ph_global, row.names = NULL)
}

add_hls_groups <- function(d) {
  d$HLS_category <- cut(d$HLS, c(-Inf, 1, 2, 3, 4, 5),
                        labels = c("0-1", "2", "3", "4", "5"))
  d$HLS_category_ordinal <- as.integer(d$HLS_category)
  d
}

cpG_cox_grid <- function(data, events, probes, adjustment, label, model_name, pair_strata = FALSE) {
  fits <- lapply(events, function(event) {
    do.call(rbind, lapply(probes, function(probe) {
      fit <- fit_cox(data, event, c(probe, adjustment), pair_strata)
      cbind(Cohort = label, Outcome = event, Model = model_name, CpG = probe, cox_rows(fit, probe))
    }))
  })
  fdr_by(do.call(rbind, fits), "P", c("Cohort", "Outcome", "Model"), family_n = length(probes))
}
