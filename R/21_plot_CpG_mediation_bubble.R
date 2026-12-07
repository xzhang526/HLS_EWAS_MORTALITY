source("R/common.R")
required_packages(c("ggplot2", "ggrepel"))
library(ggplot2)

d <- result("cpg_mediation_dftj.csv", c("Mediator", "Outcome", "Indirect_P", "Proportion"))
annotation <- result("ewas_replication.csv", c("CpG", "Gene"))
d <- d[which(d$Outcome %in% dftj_events & is.finite(d$Indirect_P) &
               d$Indirect_P >= 0 & d$Indirect_P <= 1 & is.finite(d$Proportion)), ]
if (!nrow(d)) stop("No finite mediation estimates to plot.")
d$Panel <- factor(outcome_name[d$Outcome], levels = unname(outcome_name[dftj_events]))
d$Gene <- trimws(annotation$Gene[match(d$Mediator, annotation$CpG)])
d$Has_gene <- !is.na(d$Gene) & nzchar(d$Gene) & !tolower(d$Gene) %in% c("na", "n/a", "-")
d$Label <- ifelse(d$Has_gene, gsub("\\s*;\\s*", " / ", d$Gene), d$Mediator)
d$Font <- ifelse(d$Has_gene, "italic", "plain")
positive <- d$Indirect_P[d$Indirect_P > 0]
floor_p <- if (length(positive)) min(positive) else min(1, 1 / bootstrap_reps)
d$LogP <- -log10(ifelse(d$Indirect_P == 0, floor_p, d$Indirect_P))
d$Sign <- ifelse(d$Proportion < 0, "Negative", "Non-negative")
d$Percent <- abs(d$Proportion) * 100
d <- d[order(d$Panel, d$Mediator), ]
d$Position <- ave(seq_len(nrow(d)), d$Panel, FUN = function(i) (seq_along(i) - 0.5) / length(i))
caption <- if (any(d$Indirect_P == 0)) {
  if (length(positive)) "Zero bootstrap P values are drawn at the smallest positive P value."
  else "Zero bootstrap P values are drawn at 1 divided by the number of bootstrap draws."
}
if (any(d$Proportion < 0)) caption <- c(caption, "Open circles indicate negative proportions.")
p <- ggplot(d, aes(Position, LogP)) +
  geom_point(aes(size = Percent, fill = Panel, shape = Sign), colour = "#344350", alpha = 0.88) +
  ggrepel::geom_text_repel(aes(label = Label, fontface = Font), size = 2.8,
                           seed = 2026, max.overlaps = Inf, min.segment.length = 0) +
  facet_grid(cols = vars(Panel)) +
  scale_fill_manual(values = c("#DB8D71", "#5786AC", "#62A58E"), guide = "none") +
  scale_shape_manual(values = c("Non-negative" = 21, "Negative" = 1), guide = "none") +
  scale_size_area(name = "Proportion\nmediated (%)", max_size = 8,
                  guide = guide_legend(override.aes = list(shape = 21, fill = "#A4B0B8"))) +
  scale_x_continuous(breaks = NULL, limits = c(0, 1)) +
  labs(x = NULL, y = expression(-log[10](italic(P)[indirect])), caption = paste(caption, collapse = "\n")) +
  theme_bw(base_size = 10) + theme(panel.grid.major.x = element_blank())
ggsave(figure_path("Figure_4C_CpG_mediation_bubble.pdf"), p, width = 11.1, height = 5.4)
