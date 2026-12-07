required_packages("boot")
source("R/survival_helpers.R")

# Product of coefficients on the log-hazard scale. The combined association
# is the model-derived sum of the direct and indirect associations.
mediation_fit <- function(data, mediator, event, mediator_covars, outcome_covars,
                          pair_strata = FALSE, bootstrap_unit = "participant",
                          complete_draws_only = FALSE) {
  if (is.na(bootstrap_reps) || bootstrap_reps < 2L) stop("Set HLS_BOOTSTRAP_REPS to an integer >= 2.")
  if (!bootstrap_unit %in% c("participant", "pair")) stop("Invalid bootstrap unit.")
  mediator_formula <- reformulate(c("HLS", mediator_covars), response = mediator)
  outcome_formula <- cox_formula(event, c(mediator, "HLS", outcome_covars), pair_strata)
  variables <- unique(c(all.vars(mediator_formula), all.vars(outcome_formula),
                        if (bootstrap_unit == "pair") "pair_id"))
  require_columns(data, variables)
  d <- droplevels(data[complete.cases(data[variables]), variables, drop = FALSE])

  estimate <- function(sample_data) {
    values <- rep(NA_real_, 4L)
    if (!nrow(sample_data) || !any(sample_data[[event]] == 1L)) return(values)
    tryCatch({
      a <- unname(coef(lm(mediator_formula, data = sample_data))["HLS"])
      fit <- coxph(outcome_formula, data = sample_data, ties = "efron")
      b <- unname(coef(fit)[mediator])
      direct <- unname(coef(fit)["HLS"])
      if (!all(is.finite(c(a, b, direct)))) return(values)
      indirect <- a * b
      total <- direct + indirect
      min_total <- if (complete_draws_only) 1e-10 else 0
      c(indirect, direct, total, if (abs(total) <= min_total) NA_real_ else indirect / total)
    }, error = function(e) values)
  }

  point <- if (complete_draws_only && nrow(d) < 100L) rep(NA_real_, 4L) else estimate(d)
  samples <- matrix(NA_real_, nrow = 0L, ncol = 4L)
  if (all(is.finite(point[1:3]))) {
    set.seed(123)
    if (bootstrap_unit == "pair") {
      pair_rows <- split(seq_len(nrow(d)), d$pair_id, drop = TRUE)
      resample <- function(ids, index) {
        rows <- pair_rows[ids[index]]
        sample_data <- d[unlist(rows, use.names = FALSE), , drop = FALSE]
        # Duplicate draws of one original pair must be separate Cox strata.
        sample_data$pair_id <- factor(rep(seq_along(rows), lengths(rows)))
        estimate(sample_data)
      }
      samples <- boot::boot(seq_along(pair_rows), resample, R = bootstrap_reps)$t
    } else {
      resample <- function(data, index) estimate(data[index, , drop = FALSE])
      samples <- boot::boot(d, resample, R = bootstrap_reps)$t
    }
  }
  # The archived CKB CpG analysis retained draws with all four statistics.
  if (complete_draws_only) {
    samples <- samples[rowSums(is.finite(samples)) == ncol(samples), , drop = FALSE]
  }
  success <- colSums(is.finite(samples))
  if (success[1L] < bootstrap_reps) {
    warning(mediator, " / ", event, ": ", success[1L], " successful bootstrap draws of ",
            bootstrap_reps, call. = FALSE)
  }
  min_draws <- if (complete_draws_only) min(100L, bootstrap_reps) else 1L
  ci <- vapply(seq_len(4L), function(i) {
    x <- samples[is.finite(samples[, i]), i]
    if (length(x) < max(2L, min_draws)) return(c(NA_real_, NA_real_))
    unname(quantile(x, c(0.025, 0.975)))
  }, numeric(2))
  p <- vapply(seq_len(3L), function(i) {
    x <- samples[is.finite(samples[, i]), i]
    if (length(x) < min_draws) return(NA_real_)
    min(1, 2 * min(mean(x <= 0), mean(x >= 0)))
  }, numeric(1))
  data.frame(
    Outcome = event, Mediator = mediator, N = nrow(d), Events = sum(d[[event]] == 1L),
    Bootstrap_unit = bootstrap_unit, Bootstrap_requested = bootstrap_reps,
    Bootstrap_valid = success[1L], Bootstrap_valid_proportion = success[4L],
    Indirect_HR = exp(point[1]), Indirect_Lower95 = exp(ci[1, 1]), Indirect_Upper95 = exp(ci[2, 1]),
    Indirect_P = p[1], Direct_HR = exp(point[2]), Direct_Lower95 = exp(ci[1, 2]),
    Direct_Upper95 = exp(ci[2, 2]), Direct_P = p[2], Total_HR = exp(point[3]),
    Total_Lower95 = exp(ci[1, 3]), Total_Upper95 = exp(ci[2, 3]), Total_P = p[3],
    Proportion = point[4], Proportion_Lower95 = ci[1, 4], Proportion_Upper95 = ci[2, 4]
  )
}
