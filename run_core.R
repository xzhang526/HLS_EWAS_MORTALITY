# Usage from the repository root: Rscript run_core.R [core|plots|extended|supplementary]
# Each analysis runs in a fresh R process.
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "core"
files <- list.files("R", pattern = "^[0-9]{2}_.*[.]R$", full.names = TRUE)
analyses <- c(1, 2, 4, 6, 7, 5, 8, 9, 10, 11, 12, 13, 15, 30)
plots <- c(16:27, 31)
ids <- switch(mode, core = c(analyses, plots), plots = plots,
              extended = c(analyses, 3, 14, 28, plots, 29),
              supplementary = 32:39,
              stop("Choose core, plots, extended, or supplementary."))
for (id in ids) {
  script <- files[startsWith(basename(files), sprintf("%02d_", id))]
  if (length(script) != 1L) stop("Cannot resolve script ", id)
  message("Running ", script)
  status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(script)))
  if (status != 0L) stop("Failed: ", script, call. = FALSE)
}
source("study_config.R")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), file.path(output_dir, "session_info.txt"))
