source("study_config.R")
options(stringsAsFactors = FALSE)

cells <- c("CD8T", "CD4T", "NK", "Bcell", "Mono", "Neu")
core <- c("age", "sex", cells)
social <- c("education", "occupation")
conditions <- c("hypertension", "dyslipidemia", "diabetes")
base_adjust <- c(core, social)
primary_adjust <- c(base_adjust, conditions)
lifestyle <- c("Smoking", "Alcohol", "Sleep", "Bodyshape", "Exercise")
lifestyle_names <- c(Smoking = "Smoking", Alcohol = "Alcohol consumption",
                     Sleep = "Sleep duration", Bodyshape = "Body shape",
                     Exercise = "Physical activity")
dftj_events <- c("death_all", "death_cvd", "death_cancer")
outcome_name <- c(death_all = "All-cause mortality", death_cvd = "CVD mortality",
                  death_cancer = "Cancer mortality", death_chd = "CHD mortality")
chromosome_colors <- setNames(c(
  "#2166AC", "#4393C3", "#92C5DE", "#FDDBC7", "#F4A582", "#D6604D",
  "#B2182B", "#FF7F0E", "#2CA02C", "#D62728", "#9467BD", "#8C564B",
  "#E377C2", "#7F7F7F", "#76B7B2", "#59A14F", "#EDC948", "#B07AA1",
  "#FF9DA7", "#1B9E77", "#7570B3", "#E7298A"), as.character(1:22))

required_packages <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install these R packages: ", paste(missing, collapse = ", "), call. = FALSE)
}

require_columns <- function(x, columns, label = "Input") {
  missing <- setdiff(columns, names(x))
  if (length(missing)) stop(label, " is missing: ", paste(missing, collapse = ", "), call. = FALSE)
}

require_keys <- function(x, label) {
  if (anyNA(x) || any(!nzchar(x)) || anyDuplicated(x)) {
    stop(label, " must contain unique, nonempty values.", call. = FALSE)
  }
}

read_table <- function(path, columns = NULL, col_classes = NA) {
  if (!file.exists(path)) stop("Missing file: ", path, call. = FALSE)
  if (!is.null(names(col_classes))) {
    header <- names(read.csv(path, check.names = FALSE, nrows = 0L))
    col_classes <- col_classes[names(col_classes) %in% header]
  }
  x <- read.csv(path, check.names = FALSE, na.strings = c("", "NA"),
                colClasses = if (length(col_classes)) col_classes else NA)
  require_keys(names(x), paste(path, "column names"))
  require_columns(x, columns, path)
  x
}

save_table <- function(x, filename) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  write.csv(x, file.path(output_dir, filename), row.names = FALSE, na = "")
}

result <- function(filename, columns = NULL) {
  read_table(file.path(summary_dir, filename), columns)
}

figure_path <- function(filename) {
  path <- file.path(output_dir, "figures")
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  file.path(path, filename)
}

normalize_chr <- function(x) suppressWarnings(as.integer(sub("^chr", "", as.character(x), ignore.case = TRUE)))

annotation <- function() {
  a <- read_table(file.path(input_dir, "probe_annotation.csv"), c("CpG", "CHR", "BP"))
  require_keys(a$CpG, "Probe annotation CpG identifiers")
  a$CHR <- normalize_chr(a$CHR)
  if (!"Gene" %in% names(a)) a$Gene <- NA_character_
  if (!is.numeric(a$BP)) stop("Probe BP must be numeric.", call. = FALSE)
  a
}

cohort <- function(label, columns = NULL, probes = NULL, autosomal = FALSE) {
  prefix <- file.path(input_dir, tolower(label))
  d <- read_table(paste0(prefix, "_phenotype.csv"), c("id", columns), col_classes = c(id = "character", pair_id = "character"))
  require_keys(d$id, paste(label, "phenotype IDs"))
  factors <- intersect(c("sex", "region", social, "smoking_status", "pair_id"), names(d))
  d[factors] <- lapply(d[factors], factor)
  for (v in intersect(c(lifestyle, "death_all", "death_cvd", "death_cancer", "death_chd"), names(d))) {
    if ((!is.numeric(d[[v]]) && !is.logical(d[[v]])) || any(!is.na(d[[v]]) & !d[[v]] %in% 0:1)) {
      stop(label, " ", v, " must use 0/1 coding.", call. = FALSE)
    }
    d[[v]] <- as.integer(d[[v]])
  }
  if ("HLS" %in% names(d) && (!is.numeric(d$HLS) || any(!is.na(d$HLS) & !d$HLS %in% 0:5))) {
    stop(label, " HLS must be a numeric integer score from 0 to 5.", call. = FALSE)
  }
  if ("followup" %in% names(d) && (!is.numeric(d$followup) || any(!is.na(d$followup) & (!is.finite(d$followup) | d$followup < 0)))) {
    stop(label, " followup must be in nonnegative years.", call. = FALSE)
  }
  if (is.null(probes) && !autosomal) return(list(d = d))

  path <- paste0(prefix, "_mvalues.rds")
  if (!file.exists(path)) stop("Missing file: ", path, call. = FALSE)
  m <- readRDS(path)
  if (!is.matrix(m) || !is.numeric(m) || is.null(rownames(m)) || is.null(colnames(m))) {
    stop("Expected a numeric CpG-by-participant M-value matrix in ", path, call. = FALSE)
  }
  require_keys(rownames(m), "M-value CpG IDs")
  require_keys(colnames(m), "M-value participant IDs")
  ids <- match(d$id, colnames(m))
  if (anyNA(ids)) stop(label, " phenotype IDs missing from the M-value matrix.", call. = FALSE)
  if (autosomal) {
    a <- annotation()
    probes <- rownames(m)[rownames(m) %in% a$CpG[a$CHR %in% 1:22]]
  }
  if (!length(probes) || !all(probes %in% rownames(m))) {
    stop(label, " matrix is missing required CpGs: ", paste(head(setdiff(probes, rownames(m))), collapse = ", "), call. = FALSE)
  }
  if (!identical(probes, rownames(m)) || !identical(d$id, colnames(m))) {
    m <- m[probes, ids, drop = FALSE]
  }
  list(d = d, m = m)
}

add_methylation <- function(data) {
  d <- data$d
  if (any(rownames(data$m) %in% names(d))) stop("CpG names overlap phenotype columns.", call. = FALSE)
  d[rownames(data$m)] <- as.data.frame(t(data$m))
  d
}

replicated_probes <- function() {
  x <- result("ewas_replication.csv", c("CpG", "Replicated"))
  x$CpG[which(x$Replicated)]
}

read_score <- function(label) {
  x <- read_table(file.path(output_dir, paste0(tolower(label), "_hls_ms_private.csv")),
                  c("id", "HLS_MS", "HLS_MS_z"), col_classes = c(id = "character"))
  require_keys(x$id, paste(label, "score IDs"))
  x
}

add_score <- function(d, label) {
  x <- read_score(label)
  i <- match(d$id, x$id)
  if (anyNA(i)) stop("Missing score rows for ", label, ".", call. = FALSE)
  d$HLS_MS <- x$HLS_MS[i]
  d$HLS_MS_z <- x$HLS_MS_z[i]
  d
}

fdr_by <- function(data, p_col, groups, name = "FDR", family_n = NULL) {
  data[[name]] <- rep(NA_real_, nrow(data))
  if (!nrow(data)) return(data)
  keys <- do.call(interaction, c(unname(as.list(data[groups])), list(drop = TRUE, lex.order = TRUE)))
  for (index in split(seq_len(nrow(data)), keys)) {
    p <- data[[p_col]][index]
    keep <- is.finite(p)
    n_tests <- if (is.null(family_n)) sum(keep) else family_n
    data[[name]][index[keep]] <- p.adjust(p[keep], method = "BH", n = n_tests)
  }
  data
}

paper_count <- function(observed, expected, label) {
  message(label, ": ", observed, " (manuscript reference ", expected, ")")
  if (!identical(as.integer(observed), as.integer(expected))) {
    warning("Check the archived inputs for ", label, ".", call. = FALSE)
  }
}
