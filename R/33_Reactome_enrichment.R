source("R/common.R")
required_packages(c("ReactomePA", "AnnotationDbi", "org.Hs.eg.db"))

d <- result("ewas_dftj.csv", c("Gene", "P"))
symbols <- function(x) {
  present <- as.character(x[!is.na(x) & nzchar(x)])
  unique(trimws(unlist(strsplit(present, ";", fixed = TRUE), use.names = FALSE)))
}
background <- symbols(d$Gene[is.finite(d$P)])
hits <- symbols(d$Gene[which(is.finite(d$P) & d$P < 1e-5)])
db <- org.Hs.eg.db::org.Hs.eg.db
recognized <- intersect(background, AnnotationDbi::keys(db, keytype = "SYMBOL"))
if (!length(recognized)) stop("No recognized gene symbols in the EWAS probe annotation.")
mapping <- AnnotationDbi::select(db, keys = recognized, columns = "ENTREZID", keytype = "SYMBOL")
ids <- function(x) unique(x[!is.na(x) & nzchar(x)])
target_ids <- ids(mapping$ENTREZID[mapping$SYMBOL %in% hits])
if (!length(target_ids)) stop("No mapped Entrez IDs for the DFTJ CpG hits.")
fit <- ReactomePA::enrichPathway(gene = target_ids, universe = ids(mapping$ENTREZID),
                                 organism = "human", minGSSize = 10, maxGSSize = 500,
                                 pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1,
                                 readable = TRUE)
enrichment <- as.data.frame(fit)
save_table(enrichment[order(enrichment$pvalue, enrichment$ID), ], "reactome_enrichment.csv")
