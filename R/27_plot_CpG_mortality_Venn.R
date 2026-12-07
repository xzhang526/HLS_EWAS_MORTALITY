source("R/common.R")
required_packages(c("ggvenn", "ggplot2"))

d <- result("cpg_mortality_dftj_primary.csv", c("CpG", "Outcome", "P"))
sets <- setNames(lapply(dftj_events, function(event) {
  unique(d$CpG[which(d$Outcome == event & d$P < 0.05)])
}), unname(outcome_name[dftj_events]))
p <- ggvenn::ggvenn(sets, show_percentage = FALSE,
                     fill_color = c("#367FBD", "#85B373", "#FF9FA0"), fill_alpha = 0.45)
ggplot2::ggsave(figure_path("Figure_4B_CpG_mortality_Venn.pdf"), p, width = 5, height = 4)
