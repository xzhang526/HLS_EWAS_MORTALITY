source("R/common.R")
required_packages("ggplot2")
library(ggplot2)

d <- result("hls_ms_mediation.csv", c("Cohort", "Outcome", "Indirect_HR", "Indirect_Lower95",
                                      "Indirect_Upper95", "Proportion"))
d$Panel <- paste(d$Cohort, outcome_name[d$Outcome], sep = "   ")
d$Panel <- factor(d$Panel, levels = rev(unique(d$Panel)))
d$PM <- ifelse(is.finite(d$Proportion), sprintf("%.2f%%", 100 * d$Proportion), "")
if (!any(is.finite(d$Indirect_HR))) stop("No finite HLS_MS indirect HR to draw.")
d$Proportion_position <- max(c(1, d$Indirect_Upper95), na.rm = TRUE) * 1.045
p <- ggplot(d, aes(Indirect_HR, Panel)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
  geom_errorbar(aes(xmin = Indirect_Lower95, xmax = Indirect_Upper95, colour = Cohort),
                orientation = "y", width = 0.17) +
  geom_point(aes(colour = Cohort), shape = 18, size = 3.2) +
  geom_text(aes(x = Proportion_position, label = PM), hjust = 0, size = 3) +
  scale_x_log10(expand = expansion(mult = c(.05, .24))) +
  scale_colour_manual(values = c(DFTJ = "#356C8C", CKB = "#368984"), guide = "none") +
  labs(x = "Estimated indirect association (HR and 95% CI)", y = NULL) +
  theme_classic(base_size = 9)
ggsave(figure_path("Figure_5B_HLS_MS_mediation_forest.pdf"), p, width = 5.4, height = 2.8)
