source("R/common.R")
required_packages("ggplot2")
library(ggplot2)

d <- result("hls_ms_by_hls_category.csv", c("Cohort", "HLS_group", "Lower_whisker", "Q1",
                                           "Median", "Q3", "Upper_whisker"))
d$HLS_group <- factor(d$HLS_group, levels = as.character(0:5))
d$Cohort <- factor(d$Cohort, levels = c("DFTJ", "CKB"))
p <- ggplot(d, aes(HLS_group, colour = Cohort)) +
  geom_boxplot(aes(ymin = Lower_whisker, lower = Q1, middle = Median, upper = Q3,
                   ymax = Upper_whisker), stat = "identity", width = .66) +
  facet_wrap(~Cohort, scales = "free_x") +
  scale_colour_manual(values = c(DFTJ = "#356C8C", CKB = "#368984"), guide = "none") +
  labs(x = "Healthy lifestyle score", y = "HLS methylation score") + theme_classic(base_size = 9)
ggsave(figure_path("Figure_S4_HLS_MS_by_HLS_category.pdf"), p, width = 6, height = 2.9)
