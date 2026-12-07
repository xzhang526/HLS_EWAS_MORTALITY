source("R/common.R")
source("R/survival_helpers.R")
required_packages("ggplot2")
library(ggplot2)

tertiles <- paste("Tertile", 1:3)
colors <- setNames(c("#3B8BC2", "#65A765", "#C94C4C"), tertiles)
make_groups <- function(d) {
  cutpoints <- unname(quantile(d$HLS_MS, c(1 / 3, 2 / 3), na.rm = TRUE, type = 7))
  if (any(!is.finite(cutpoints)) || diff(cutpoints) <= 0) stop("Cannot define distinct HLS_MS tertiles.")
  d$Tertile <- cut(d$HLS_MS, c(-Inf, cutpoints, Inf), labels = tertiles, include.lowest = TRUE)
  list(data = d[complete.cases(d[c("followup", "death_all", "Tertile")]), , drop = FALSE],
       cutpoints = cutpoints)
}
km_fit <- function(d, panel) {
  if (nrow(d) == 0L) stop("No eligible records for ", panel)
  fit <- survfit(Surv(followup, death_all) ~ Tertile, data = d)
  step <- summary(fit, censored = TRUE, data.frame = TRUE)
  step$Tertile <- sub("^Tertile=", "", step$strata)
  first <- data.frame(Time = 0, Risk = 0, Tertile = names(fit$strata))
  first$Tertile <- sub("^Tertile=", "", first$Tertile)
  curves <- rbind(first, data.frame(Time = step$time, Risk = 1 - step$surv, Tertile = step$Tertile))
  curves$Panel <- panel
  censor <- data.frame(Time = step$time, Risk = 1 - step$surv,
                       Tertile = step$Tertile, Panel = panel)
  censor <- censor[step$n.censor > 0, , drop = FALSE]
  test <- if (length(unique(d$Tertile)) > 1L && sum(d$death_all) > 0L)
    survdiff(Surv(followup, death_all) ~ Tertile, data = d) else NULL
  df <- if (is.null(test)) 0 else sum(test$exp > 0) - 1L
  p <- if (df < 1L) NA_real_ else pchisq(test$chisq, df = df, lower.tail = FALSE)
  stats <- data.frame(Panel = panel, Tertile = tertiles,
                      N = as.integer(table(factor(d$Tertile, levels = tertiles))),
                      Events = vapply(tertiles, function(g) sum(d$death_all[d$Tertile == g]), integer(1)),
                      Log_rank_P = p)
  list(curves = curves, censor = censor, stats = stats)
}

dftj <- make_groups(add_score(cohort("DFTJ", c("followup", "death_all"))$d, "DFTJ"))
d <- dftj$data
# The fixed score was derived in full DFTJ. The split describes risk stratification.
if (file.exists(km_split_file)) {
  archived_split <- read_table(km_split_file, c("id", "split"), col_classes = c(id = "character"))
  require_keys(archived_split$id, "Archived KM split IDs")
  allocation <- archived_split$split[match(d$id, archived_split$id)]
  if (!all(allocation %in% c("training", "validation"))) {
    stop("Every eligible DFTJ participant needs a training or validation assignment.")
  }
  training <- which(allocation == "training")
  validation <- which(allocation == "validation")
  split_source <- "Archived assignments"
} else {
  set.seed(km_seed)
  split_rows <- split(seq_len(nrow(d)), d$Tertile, drop = TRUE)
  training <- sort(unlist(lapply(split_rows, function(i) {
    i[sample.int(length(i), size = floor(km_train_fraction * length(i)))]
  }), use.names = FALSE))
  validation <- setdiff(seq_len(nrow(d)), training)
  split_source <- "Seeded 7:3 split within tertiles"
  message("Using a seeded descriptive split. Supply dftj_km_split.csv for the archived assignments.")
}
plots <- list(km_fit(d[training, , drop = FALSE], "DFTJ training subset"),
              km_fit(d[validation, , drop = FALSE], "DFTJ validation subset"))
save_table(data.frame(Cohort = "DFTJ", Lower = dftj$cutpoints[1], Upper = dftj$cutpoints[2]),
           "hls_ms_km_cutpoints.csv")
draw_panels <- function(panels, filename) {
  curves <- do.call(rbind, lapply(panels, "[[", "curves"))
  cens <- do.call(rbind, lapply(panels, "[[", "censor"))
  stat <- do.call(rbind, lapply(panels, "[[", "stats"))
  panel_order <- unique(curves$Panel)
  curves$Panel <- factor(curves$Panel, levels = panel_order)
  cens$Panel <- factor(cens$Panel, levels = panel_order)
  labels <- unique(stat[c("Panel", "Log_rank_P")])
  labels$Panel <- factor(labels$Panel, levels = panel_order)
  labels$Text <- ifelse(is.na(labels$Log_rank_P), "",
                        ifelse(labels$Log_rank_P < 0.001, "Log-rank P < 0.001",
                               sprintf("Log-rank P = %.3f", labels$Log_rank_P)))
  p <- ggplot(curves, aes(Time, Risk, color = Tertile, group = Tertile)) +
    geom_step(linewidth = 0.75) + geom_point(data = cens, shape = 3, size = 1.1) +
    geom_text(data = labels, aes(x = Inf, y = Inf, label = Text), vjust = 1.5,
              hjust = 1.08, size = 3.1, inherit.aes = FALSE) +
    scale_color_manual(values = colors, drop = FALSE) + facet_wrap(~Panel, nrow = 1) +
    labs(x = "Follow-up time (years)", y = "Cumulative all-cause mortality", color = "HLS_MS") +
    theme_bw(base_size = 10) + theme(panel.grid = element_blank(), legend.position = "bottom")
  ggsave(figure_path(filename), p, width = 4.8 * length(panels), height = 3.5)
  stat
}
save_table(cbind(draw_panels(plots, "Figure_5C_DFTJ_KM.pdf"), Split_source = split_source),
           "hls_ms_km_dftj_summary.csv")

ckb_pheno <- cohort("CKB", "followup")$d
if ("death_all" %in% names(ckb_pheno)) {
  ckb <- make_groups(add_score(ckb_pheno, "CKB"))
  save_table(draw_panels(list(km_fit(ckb$data, "CKB")), "CKB_HLS_MS_KM.pdf"),
             "hls_ms_km_ckb_summary.csv")
}
