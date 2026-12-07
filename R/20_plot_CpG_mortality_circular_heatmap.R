source("R/common.R")

d <- result("cpg_mortality_dftj_primary.csv", c("Outcome", "CpG", "HR", "P", "FDR"))
a <- result("ewas_replication.csv", c("CpG", "CHR", "BP", "Replicated"))
a <- a[which(a$Replicated & a$CpG %in% d$CpG), ]
a$CHR <- normalize_chr(a$CHR)
a <- a[order(a$CHR, a$BP, a$CpG), ]
probes <- a$CpG
n <- length(probes)
if (n == 0L) stop("No replicated CpGs for the circular mortality heatmap.")
rings <- c(death_all = 0.75, death_cvd = 0.63, death_cancer = 0.51)
# Start on one side of the 45-degree gap at the bottom.
angles <- seq(11 * pi / 8, -3 * pi / 8, length.out = n + 1L)
centers <- (head(angles, -1) + tail(angles, -1)) / 2
log_hr <- log2(d$HR[which(d$HR > 0 & is.finite(d$HR))])
if (!length(log_hr)) stop("No valid hazard ratios in the mortality table.")
limit <- max(abs(log_hr))
if (limit == 0) limit <- 1
palette <- colorRampPalette(c("#CC0000", "white", "#2166AC"))(257L)
hr_color <- function(hr) {
  if (!is.finite(hr) || hr <= 0) return("#E2E2E2")
  palette[1 + round(256 * (log2(hr) + limit) / (2 * limit))]
}
sector <- function(i, low, high, fill) {
  arc <- seq(angles[i], angles[i + 1], length.out = 12L)
  polygon(c(low * cos(arc), high * cos(rev(arc))),
          c(low * sin(arc), high * sin(rev(arc))), col = fill, border = "white", lwd = 0.3)
}

draw <- function() {
  par(mar = c(0.4, 0.4, 0.4, 0.4), xpd = NA)
  plot.new()
  plot.window(xlim = c(-1.13, 1.13), ylim = c(-1.13, 1.13), asp = 1)
  for (i in seq_len(n)) {
    chr_color <- chromosome_colors[as.character(a$CHR[i])]
    if (is.na(chr_color)) chr_color <- "#D0D0D0"
    sector(i, 0.875, 0.905, chr_color)
    deg <- centers[i] * 180 / pi
    if (cos(centers[i]) < 0) deg <- deg + 180
    text(0.976 * cos(centers[i]), 0.976 * sin(centers[i]), probes[i], srt = deg, cex = 0.54)
  }
  for (event in names(rings)) {
    low <- rings[[event]]
    sub <- d[d$Outcome == event, , drop = FALSE]
    index <- match(probes, sub$CpG)
    for (i in seq_len(n)) {
      j <- index[i]
      sector(i, low, low + 0.12, hr_color(sub$HR[j]))
      star <- if (isTRUE(sub$FDR[j] < .05)) "**" else if (isTRUE(sub$P[j] < .05)) "*" else ""
      if (nzchar(star)) text((low + .06) * cos(centers[i]), (low + .06) * sin(centers[i]), star, cex = 0.7)
    }
    text(0, -(low + 0.06), outcome_name[event], cex = 0.62)
  }
  edges <- seq(-0.24, 0.24, length.out = length(palette) + 1L)
  text(0, 0.13, "Hazard ratio", cex = 0.7, font = 2)
  rect(head(edges, -1), .035, tail(edges, -1), .075, col = palette, border = NA)
  text(c(-.24, 0, .24), -.018, format(signif(2^c(-limit, 0, limit), 2), trim = TRUE), cex = .63)
  text(0, -.15, "*  P < 0.05     **  FDR < 0.05", cex = .65)
}
pdf(figure_path("Figure_4A_CpG_mortality_circular_heatmap.pdf"), width = 6, height = 6, useDingbats = FALSE)
tryCatch(draw(), finally = dev.off())
