source("R/common.R")
source("R/auxiliary_regression.R")

adjust <- c(primary_adjust, "Alcohol", "Bodyshape", "Sleep", "pack_years")
d <- add_score(cohort("DFTJ", c(adjust, "smoking_status", "total_met"))$d, "DFTJ")
current <- d[which(d$smoking_status == "Current" & is.finite(d$total_met) & d$total_met >= 0), ]
met <- c("0", ">0-21", ">21-42", ">42")
current$MET_group <- cut(current$total_met, c(-Inf, 0, 21, 42, Inf), labels = met)
vars <- c("HLS_MS", "MET_group", adjust)
d_complete <- current[complete.cases(current[vars]), ]
met_results <- lm_terms(d_complete, "HLS_MS", c("MET_group", adjust), paste0("MET_group", met[-1]))
reference <- data.frame(Term = "MET_group0", N = nrow(d_complete), Estimate = 0,
                        SE = NA_real_, Lower95 = NA_real_, Upper95 = NA_real_, P = NA_real_)
met_results <- rbind(reference, met_results)
met_results$Group_N <- as.integer(table(factor(d_complete$MET_group, levels = met)))
save_table(met_results, "dftj_current_smoker_MET_categories.csv")
