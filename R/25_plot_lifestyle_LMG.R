source("R/common.R")
required_packages("ggplot2")
library(ggplot2)

d <- result("lifestyle_lmg.csv", c("Target", "Component", "Contribution_pct"))
d <- d[d$Target != "HLS_MS_z", ]
d$Target <- factor(d$Target, levels = unique(d$Target))
d$Component <- factor(d$Component, levels = lifestyle, labels = unname(lifestyle_names[lifestyle]))
p <- ggplot(d, aes(Target, Contribution_pct, fill = Component)) +
  geom_col(width = .86) +
  scale_fill_manual(values = c("#356C8C", "#DB8D71", "#B0A9CA", "#62A58E", "#E1BD63")) +
  scale_y_continuous(breaks = c(0, 25, 50, 75, 100), expand = expansion(mult = c(0, .03))) +
  labs(x = NULL, y = "Relative LMG contribution (%)", fill = NULL) +
  guides(fill = guide_legend(nrow = 1)) + theme_classic(base_size = 9) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5.5),
        legend.position = "bottom")
ggsave(figure_path("Figure_3B_lifestyle_LMG.pdf"), p, width = 7, height = 3.2)
