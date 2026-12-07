source("R/common.R")

dftj <- result("ewas_dftj.csv", c("CpG", "CHR", "BP", "P", "Bonferroni_P"))
ckb <- result("ewas_ckb.csv", c("CpG", "CHR", "BP", "P"))
cohorts <- list(DFTJ = dftj, CKB = ckb)
chr_lengths <- vapply(1:22, function(chr) {
  position <- unlist(lapply(cohorts, function(d) d$BP[which(normalize_chr(d$CHR) == chr)]))
  max(c(0, position[is.finite(position)]))
}, numeric(1))
genome_size <- sum(chr_lengths)
if (genome_size <= 0) stop("No valid autosomal positions for the circular Manhattan plot.")
space <- genome_size * 0.005
offsets <- c(0, head(cumsum(chr_lengths + space), -1))
circumference <- sum(chr_lengths + space)
angle <- function(position) pi / 2 - 2 * pi * position / circumference
threshold <- unique(dftj$Bonferroni_P[is.finite(dftj$Bonferroni_P)])
if (length(threshold) != 1L || threshold <= 0 || threshold >= 1) stop("Invalid DFTJ significance threshold.")
cutoff <- -log10(threshold)
origins <- c(DFTJ = 0.66, CKB = 0.32)
ring_width <- 0.27
angles <- seq(0, 2 * pi, length.out = 800)

draw <- function() {
  par(mar = c(0.4, 0.4, 0.4, 0.4))
  plot.new()
  plot.window(xlim = c(-1.14, 1.14), ylim = c(-1.14, 1.14), asp = 1)
  for (i in seq_along(cohorts)) {
    label <- names(cohorts)[i]
    d <- cohorts[[i]]
    d$CHR <- normalize_chr(d$CHR)
    keep <- which(d$CHR %in% 1:22 & is.finite(d$BP) & d$BP > 0 &
                    is.finite(d$P) & d$P >= 0 & d$P <= 1)
    if (!length(keep)) stop("No plottable EWAS statistics in ", label)
    d <- d[keep, , drop = FALSE]
    log_p <- -log10(pmax(d$P, .Machine$double.xmin))
    ring_max <- max(log_p, cutoff) * 1.04
    theta <- angle(offsets[d$CHR] + d$BP)
    radius <- origins[i] + ring_width * log_p / ring_max
    for (border in origins[i] + c(0, ring_width)) {
      lines(cos(angles) * border, sin(angles) * border, col = "#D9D9D9", lwd = 0.4)
    }
    points(cos(theta) * radius, sin(theta) * radius, pch = 16, cex = 0.13,
           col = chromosome_colors[as.character(d$CHR)])
    r_cut <- origins[i] + ring_width * cutoff / ring_max
    lines(cos(angles) * r_cut, sin(angles) * r_cut, col = "#B33232", lwd = 0.75)
  }
  shown <- which(chr_lengths > 0)
  label_angle <- angle(offsets[shown] + chr_lengths[shown] / 2)
  text(1.02 * cos(label_angle), 1.02 * sin(label_angle),
       labels = shown, cex = 0.60, col = "#172B3C")
  text(0, 0.045, "DFTJ outer track", cex = 0.66)
  text(0, -0.045, "CKB inner track", cex = 0.66)
}

pdf(figure_path("Figure_2A_circular_Manhattan.pdf"), width = 4.2, height = 4.2, useDingbats = FALSE)
tryCatch(draw(), finally = dev.off())
