# Unmoderated ordinary least squares, equivalent to per-probe lm() t tests.
# Process complete probes in blocks and refit the design per incomplete probe.
fit_ewas <- function(data, exposure, covariates, block_size = ewas_block_size,
                     participant_rows = seq_len(nrow(data$d))) {
  d <- data$d
  vars <- c(exposure, covariates)
  require_columns(d, vars)
  if (!is.numeric(d[[exposure]])) stop(exposure, " must be numeric.")
  if (is.na(block_size) || block_size < 1L) stop("Invalid EWAS block size.")
  valid <- complete.cases(d[vars])
  for (v in vars[vapply(d[vars], is.numeric, logical(1))]) valid <- valid & is.finite(d[[v]])
  rows <- participant_rows[valid[participant_rows]]
  if (!length(rows)) stop("No complete EWAS phenotype records.")
  d <- droplevels(d[rows, , drop = FALSE])
  varies <- vapply(d[covariates], function(v) length(unique(v)) > 1L, logical(1))
  design <- model.matrix(reformulate(c(exposure, covariates[varies])), d)
  j <- match(exposure, colnames(design))
  ids <- rownames(data$m)
  out <- matrix(NA_real_, nrow = length(ids), ncol = 4L,
                dimnames = list(NULL, c("Estimate", "SE", "P", "N")))

  fit_block <- function(x, y) {
    q <- qr(x)
    n <- nrow(x)
    df <- n - q$rank
    base <- matrix(NA_real_, nrow = ncol(y), ncol = 4L)
    base[, 4] <- n
    if (df <= 0L || !q$rank) return(base)
    j_pivot <- match(j, q$pivot[seq_len(q$rank)])
    if (is.na(j_pivot)) return(base)
    r <- qr.R(q)[seq_len(q$rank), seq_len(q$rank), drop = FALSE]
    unscaled <- sqrt(chol2inv(r)[j_pivot, j_pivot])
    estimates <- as.matrix(qr.coef(q, y))[j, ]
    residuals <- matrix(qr.resid(q, y), nrow = n, ncol = ncol(y))
    se <- unscaled * sqrt(colSums(residuals^2) / df)
    p <- 2 * pt(abs(estimates / se), df = df, lower.tail = FALSE)
    cbind(estimates, se, p, n)
  }

  for (first in seq.int(1L, length(ids), by = block_size)) {
    idx <- seq.int(first, min(first + block_size - 1L, length(ids)))
    values <- t(data$m[idx, rows, drop = FALSE])
    complete <- is.finite(values)
    full <- colSums(complete) == nrow(values)
    if (any(full)) out[idx[full], ] <- fit_block(design, values[, full, drop = FALSE])
    for (k in which(!full)) {
      keep <- complete[, k]
      if (sum(keep) > 1L) {
        out[idx[k], ] <- fit_block(design[keep, , drop = FALSE], values[keep, k, drop = FALSE])
      } else out[idx[k], "N"] <- sum(keep)
    }
  }
  a <- annotation()
  ai <- match(ids, a$CpG)
  data.frame(CpG = ids, CHR = a$CHR[ai], BP = a$BP[ai], Gene = a$Gene[ai], out)
}

check_ewas_scope <- function(table, expected, cohort_label) {
  paper_count(nrow(table), expected, paste(cohort_label, "autosomal CpGs"))
  message(cohort_label, ": ", sum(is.finite(table$P)), " CpGs with valid tests")
}

compare_ewas <- function(x, y, cpgs = NULL) {
  idx <- which(x$CpG %in% y$CpG)
  if (!is.null(cpgs)) idx <- idx[x$CpG[idx] %in% cpgs]
  k <- match(x$CpG[idx], y$CpG)
  do.call(rbind, lapply(c("Estimate", "neglog10P"), function(field) {
    a <- x$Estimate[idx]
    b <- y$Estimate[k]
    if (field == "neglog10P") {
      a <- -log10(pmax(x$P[idx], .Machine$double.xmin))
      b <- -log10(pmax(y$P[k], .Machine$double.xmin))
    }
    valid <- is.finite(a) & is.finite(b)
    a <- a[valid]
    b <- b[valid]
    test <- if (length(a) > 2L && sd(a) > 0 && sd(b) > 0) cor.test(a, b) else NULL
    data.frame(Field = field, N = length(a), Pearson_r = if (is.null(test)) NA_real_ else unname(test$estimate),
               P = if (is.null(test)) NA_real_ else test$p.value)
  }))
}
