source("R/common.R")
required_packages("ggplot2")
library(ggplot2)

d <- result("hls_ms_mortality_primary.csv", c("Cohort", "Outcome", "HR", "Lower95", "Upper95"))
d$Panel <- paste(d$Cohort, outcome_name[d$Outcome], sep = "   ")
d$Panel <- factor(d$Panel, levels = rev(unique(d$Panel)))
p <- ggplot(d, aes(HR, Panel, colour = Cohort)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = Lower95, xmax = Upper95), orientation = "y", width = 0.14) +
  geom_point(size = 2.7) + scale_x_log10() +
  scale_colour_manual(values = c(DFTJ = "#356C8C", CKB = "#368984"), guide = "none") +
  labs(x = "Hazard ratio per 1-SD higher HLS_MS (95% CI)", y = NULL) +
  theme_classic(base_size = 9)
ggsave(figure_path("Figure_5A_HLS_MS_mortality_forest.pdf"), p, width = 5.4, height = 2.8)
