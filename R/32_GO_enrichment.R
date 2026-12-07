source("R/common.R")
required_packages("missMethyl")

d <- result("ewas_dftj.csv", c("CpG", "P"))
background <- d$CpG[which(is.finite(d$P))]
hits <- d$CpG[which(is.finite(d$P) & d$P < 1e-5)]
if (!length(hits)) stop("No DFTJ CpGs pass the suggestive threshold.")
# The archived gometh call used its default 450K probe annotation.
go <- missMethyl::gometh(sig.cpg = hits, all.cpg = background,
                         collection = "GO", array.type = "450K", plot.bias = FALSE)
go <- data.frame(GO = rownames(go), go, row.names = NULL)
go$FDR <- p.adjust(go$P.DE, method = "BH")
save_table(go[order(go$P.DE, go$GO), ], "go_enrichment.csv")
