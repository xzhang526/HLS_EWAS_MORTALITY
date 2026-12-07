source("R/common.R")
required_packages("cmprsk")

probes <- read_table("model/published_cpg_panel.csv", "CpG")$CpG
require_keys(probes, "Published Table S19 CpGs")
d <- add_methylation(cohort("DFTJ", c("followup", dftj_events, primary_adjust), probes))
if (any((d$death_cvd == 1L | d$death_cancer == 1L) & d$death_all == 0L, na.rm = TRUE)) {
  stop("Cause-specific deaths must be a subset of all deaths.")
}
competing_event <- c(death_cvd = "death_cancer", death_cancer = "death_cvd")
rows <- lapply(names(competing_event), function(event) {
  # The archived Table S19 analysis used the paired cause as its competing event.
  status <- ifelse(d[[event]] == 1L, 1L,
                   ifelse(d[[competing_event[[event]]]] == 1L, 2L, 0L))
  do.call(rbind, lapply(probes, function(probe) {
    columns <- c("followup", probe, primary_adjust)
    keep <- complete.cases(d[columns], status)
    complete <- droplevels(d[keep, columns, drop = FALSE])
    complete_status <- status[keep]
    design <- model.matrix(reformulate(c(probe, primary_adjust)), complete)[, -1L, drop = FALSE]
    fit <- cmprsk::crr(ftime = complete$followup, fstatus = complete_status, cov1 = design,
                       failcode = 1, cencode = 0)
    if (!isTRUE(fit$converged)) warning(event, " ", probe, ": Fine–Gray fit did not converge.", call. = FALSE)
    i <- match(probe, names(fit$coef))
    beta <- if (isTRUE(fit$converged)) unname(fit$coef[i]) else NA_real_
    se <- if (isTRUE(fit$converged)) sqrt(fit$var[i, i]) else NA_real_
    data.frame(Outcome = event, CpG = probe, N = nrow(complete), Events = sum(complete_status == 1L),
               Competing_events = sum(complete_status == 2L), SHR = exp(beta), Lower95 = exp(beta - qnorm(.975) * se),
               Upper95 = exp(beta + qnorm(.975) * se), P = 2 * pnorm(abs(beta / se), lower.tail = FALSE))
  }))
})
save_table(fdr_by(do.call(rbind, rows), "P", "Outcome", family_n = length(probes)),
           "cpg_mortality_dftj_fine_gray.csv")
