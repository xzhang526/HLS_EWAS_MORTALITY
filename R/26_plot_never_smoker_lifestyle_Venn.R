source("R/common.R")
required_packages(c("ggvenn", "ggplot2"))

d <- result("lifestyle_components_never.csv", c("CpG", "Component", "P"))
components <- setdiff(lifestyle, "Smoking")
sets <- setNames(lapply(components, function(component) {
  unique(d$CpG[which(d$Component == component & d$P < 0.05)])
}), unname(lifestyle_names[components]))
p <- ggvenn::ggvenn(sets, show_percentage = FALSE,
                     fill_color = c("#DB8D71", "#B0A9CA", "#62A58E", "#E1BD63"), fill_alpha = 0.45)
ggplot2::ggsave(figure_path("Figure_3C_never_smoker_lifestyle_Venn.pdf"), p, width = 5, height = 4)
