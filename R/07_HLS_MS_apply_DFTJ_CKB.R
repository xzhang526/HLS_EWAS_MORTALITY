source("R/common.R")

weights_path <- switch(score_weights_mode,
  published = "model/published_hls_ms_weights.csv",
  refit = file.path(output_dir, "hls_ms_refit_weights.csv"),
  stop("HLS_SCORE_WEIGHTS must be published or refit.")
)
weights <- read_table(weights_path, c("CpG", "Coefficient"))
require_keys(weights$CpG, "HLS_MS weight CpGs")
if (!nrow(weights) || !all(is.finite(weights$Coefficient)) || any(weights$Coefficient == 0)) {
  stop("HLS_MS weights must be finite and nonzero.")
}

for (label in c("DFTJ", "CKB")) {
  x <- cohort(label, "HLS", weights$CpG)
  # Score is a weighted sum on original M-value scale, using CpG weights only.
  raw <- as.vector(crossprod(weights$Coefficient, x$m))
  raw[!is.finite(raw)] <- NA_real_
  if (!is.finite(sd(raw, na.rm = TRUE)) || sd(raw, na.rm = TRUE) == 0) {
    stop("The ", label, " score has insufficient variation.")
  }
  z <- as.numeric(scale(raw))
  save_table(data.frame(id = x$d$id, HLS_MS = raw, HLS_MS_z = z),
             paste0(tolower(label), "_hls_ms_private.csv"))
}
