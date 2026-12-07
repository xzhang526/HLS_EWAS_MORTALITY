source("R/common.R")
source("R/auxiliary_regression.R")

probes <- read_table("model/published_mortality_mediation_panel.csv", "CpG")$CpG
archived <- file.path(input_dir, "shiyan_eqtm_summary.csv")
if (file.exists(archived)) {
  # The original working script read precomputed regression estimates.
  d <- read_table(archived, c("IlmnID", "gene_id", "eQTM_Pval"))
  d <- d[which(d$IlmnID %in% probes & is.finite(d$eQTM_Pval) &
                 d$eQTM_Pval >= 0 & d$eQTM_Pval <= 1), , drop = FALSE]
} else {
  adjust <- c(core, "bmi", "smoking_status")
  d_pheno <- add_methylation(cohort("Shiyan", adjust, probes))
  cpg_loc <- read_table(file.path(input_dir, "shiyan_cpg_grch38.csv"), c("CpG", "CHR", "BP"))
  genes <- read_table(file.path(input_dir, "shiyan_genes_grch38.csv"), c("gene_id", "CHR", "Start", "End"))
  require_keys(cpg_loc$CpG, "GRCh38 CpG identifiers")
  require_keys(genes$gene_id, "GRCh38 gene identifiers")
  if (!all(probes %in% cpg_loc$CpG)) stop("Missing GRCh38 coordinates for one or more candidate CpGs.")
  cpg_loc <- cpg_loc[match(probes, cpg_loc$CpG), ]
  expression <- readRDS(file.path(input_dir, "shiyan_expression_log2tpm.rds"))
  if (!is.matrix(expression) || !is.numeric(expression) ||
      is.null(rownames(expression)) || is.null(colnames(expression))) {
    stop("Expected a numeric genes-by-participants log2(TPM + 1) matrix.")
  }
  require_keys(rownames(expression), "Expression gene IDs")
  require_keys(colnames(expression), "Expression participant IDs")
  sample_index <- match(d_pheno$id, colnames(expression))
  if (anyNA(sample_index)) stop("Some Shiyan participants have no matching expression sample.")
  genes <- genes[genes$gene_id %in% rownames(expression), , drop = FALSE]
  genes$CHR <- normalize_chr(genes$CHR)
  cpg_loc$CHR <- normalize_chr(cpg_loc$CHR)
  d <- do.call(rbind, lapply(seq_len(nrow(cpg_loc)), function(i) {
    probe <- cpg_loc$CpG[i]
    bp <- cpg_loc$BP[i]
    idx <- which(genes$CHR == cpg_loc$CHR[i] & genes$Start <= bp + 1e6 & genes$End >= bp - 1e6)
    do.call(rbind, lapply(idx, function(j) {
      gene <- genes$gene_id[j]
      model_data <- d_pheno
      model_data$expression <- expression[gene, sample_index]
      fit <- lm_terms(model_data, "expression", c(probe, adjust), probe)
      data.frame(IlmnID = probe, gene_id = gene, N = fit$N, eQTM_Beta = fit$Estimate,
                 eQTM_SE = fit$SE, eQTM_Pval = fit$P)
    }))
  }))
}
if (is.null(d) || !nrow(d)) stop("No CpG–gene pairs available for the cis analysis.")
require_keys(paste(d$IlmnID, d$gene_id), "CpG–gene pairs")
paper_count(nrow(d), 344L, "Shiyan cis CpG–gene pairs")
d$eQTM_FDR <- p.adjust(d$eQTM_Pval, method = "BH")
save_table(d[order(match(d$IlmnID, probes), d$eQTM_Pval), ], "shiyan_cis_eqtm.csv")
