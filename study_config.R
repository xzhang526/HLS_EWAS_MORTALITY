# Run all scripts from this repository's root. Environment variables can point
# to folders outside the repository. The defaults are ignored by Git.
input_dir <- Sys.getenv("HLS_INPUT_DIR", "private")
output_dir <- Sys.getenv("HLS_OUTPUT_DIR", "results")
summary_dir <- Sys.getenv("HLS_SUMMARY_DIR", output_dir)
score_weights_mode <- Sys.getenv("HLS_SCORE_WEIGHTS", "published") # published / refit
bootstrap_reps <- as.integer(Sys.getenv("HLS_BOOTSTRAP_REPS", "1000"))
ewas_block_size <- as.integer(Sys.getenv("HLS_EWAS_BLOCK_SIZE", "512"))

# Primary EWAS uses established, QC-passed autosomal probe sets.
dftj_reported_probes <- 777307L
ckb_reported_probes <- 747726L
reference_counts <- c(discovered = 87L, replicated = 48L, weights = 32L)
volcano_p_cutoff <- c(DFTJ = 0.05 / dftj_reported_probes, CKB = 1e-5)

# CKB mortality and HLS_MS mediation settings use the standardized names in
# README.md. Verify the HLS_MS mediation settings against its archived run.
ckb_cox_adjust <- c("age", "sex", "region", "CD8T", "CD4T", "NK", "Bcell", "Mono", "Neu")
ckb_mediator_adjust <- ckb_cox_adjust
ckb_mediation_adjust <- ckb_cox_adjust
ckb_mediation_pair_strata <- TRUE
ckb_bootstrap_unit <- "pair"              # pair / participant
ckb_cpg_mortality_event <- "death_chd"    # Table S15
ckb_score_mediation_event <- "death_chd"  # Table S24
ckb_score_mortality_event <- "death_chd"  # Table S17

# Table S23 and med_results_ckb.csv. The archived death.x represents CHD death.
# The Cox outcome model is stratified by the original case_index. The
# bootstrap resamples participant rows and keeps the original pair labels.
ckb_cpg_mediation_event <- "death_chd"
ckb_cpg_mediation_adjust <- c("age", "sex", "education", "occupation", "region",
                              "hypertension", "dyslipidemia", "diabetes",
                              "CD8T", "CD4T", "NK", "Bcell", "Mono", "Neu")

# Table S12 and Figure 3D follow the archived model among 2,360 never smokers.
never_component_adjust <- c("age", "sex", "CD8T", "CD4T", "NK", "Bcell", "Mono")
km_split_file <- Sys.getenv("HLS_DFTJ_KM_SPLIT", file.path(input_dir, "dftj_km_split.csv"))
km_seed <- 111L
km_train_fraction <- 0.70
