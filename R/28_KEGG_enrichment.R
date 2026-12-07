source("R/common.R")
required_packages("missMethyl")

d <- result("ewas_dftj.csv", c("CpG", "P"))
background <- d$CpG[is.finite(d$P)]
hits <- d$CpG[which(d$P < 1e-5)]
if (!length(hits)) stop("No DFTJ CpGs pass the suggestive 1e-5 threshold.")
# Match the default 450K probe annotation in the archived gometh call.
output <- missMethyl::gometh(sig.cpg = hits, all.cpg = background,
                            collection = "KEGG", array.type = "450K", plot.bias = FALSE)
table <- data.frame(Pathway = rownames(output), output, row.names = NULL)
table$FDR <- p.adjust(table$P.DE, method = "BH")
save_table(table[order(table$P.DE, table$Pathway), ], "kegg_enrichment.csv")
