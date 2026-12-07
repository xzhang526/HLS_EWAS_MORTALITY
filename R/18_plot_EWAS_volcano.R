source("R/common.R")
required_packages(c("ggplot2", "ggrastr"))
library(ggplot2)

for (label in c("DFTJ", "CKB")) {
  d <- result(paste0("ewas_", tolower(label), ".csv"), c("P", "Estimate"))
  cutoff <- volcano_p_cutoff[[label]]
  d <- d[is.finite(d$Estimate) & is.finite(d$P) & d$P >= 0 & d$P <= 1, , drop = FALSE]
  d$LogP <- -log10(pmax(d$P, .Machine$double.xmin))
  d$Direction <- with(d, ifelse(P < cutoff & Estimate > 0, "Higher",
                                ifelse(P < cutoff & Estimate < 0, "Lower", "Below cutoff")))
  p <- ggplot(d, aes(Estimate, LogP, color = Direction)) +
    ggrastr::geom_point_rast(size = 0.4, raster.dpi = 300) +
    geom_hline(yintercept = -log10(cutoff), linetype = "dashed", linewidth = 0.3) +
    scale_color_manual(values = c("Higher" = "#CC0000", "Lower" = "#2F5688", "Below cutoff" = "#BBBBBB")) +
    labs(title = label, x = "EWAS coefficient", y = expression(-log[10](italic(P)))) +
    theme_bw(base_size = 8) +
    theme(legend.position = "none", panel.grid = element_blank())
  ggsave(figure_path(paste0("Figure_2C_volcano_", label, ".pdf")), p, width = 2.5, height = 2.3)
}
