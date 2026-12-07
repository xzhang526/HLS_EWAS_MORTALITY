source("R/common.R")
required_packages("ggplot2")
library(ggplot2)

d <- result("kegg_enrichment.csv", c("Description", "P.DE", "DE"))
d <- d[which(is.finite(d$P.DE) & d$P.DE >= 0 & d$P.DE <= 1), ]
if (!nrow(d)) stop("No valid KEGG results to plot.")
d <- head(d[order(d$P.DE, d$Description), , drop = FALSE], 20L)
d$LogP <- -log10(pmax(d$P.DE, .Machine$double.xmin))
d$Description <- reorder(d$Description, d$LogP)
p <- ggplot(d, aes(LogP, Description, colour = LogP, size = DE)) +
  geom_point() + scale_colour_gradient(low = "#5688AE", high = "#C6594F") +
  labs(x = expression(-log[10](italic(P))), y = NULL, colour = expression(-log[10](italic(P))),
       size = "CpG-mapped gene hits") + theme_classic(base_size = 9)
ggsave(figure_path("Figure_2D_KEGG_enrichment.pdf"), p, width = 6.8,
       height = max(2.8, 1.35 + .28 * nrow(d)))
