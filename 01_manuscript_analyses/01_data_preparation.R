

if (!exists("PROJECT_ROOT")) {
  if (!file.exists("config.R")) stop("Run scripts from the repository root.")
  source("config.R")
}
source(file.path(CODE_ROOT, "00_common.R"))
suppressPackageStartupMessages({
  library(dplyr)
  library(edgeR)
})

PREP_DIR <- file.path(MAIN_OUT, "data_prep")
dir.create(PREP_DIR, showWarnings = FALSE, recursive = TRUE)

raw_ok <- file.exists(PATHS$star_counts) && file.exists(PATHS$tpm) &&
  file.exists(PATHS$probemap) && file.exists(PATHS$gene_type)

if (raw_ok) {

  # ---- 1. gene annotation -----------------------------------------------------
  gene_type <- fread(PATHS$gene_type)
  pro_gene <- gene_type %>%
    dplyr::filter(gene_type == "protein_coding") %>%
    dplyr::pull(gene_name)
  gene_infor <- fread(PATHS$probemap)[, 1:2]

  # ---- 2. count matrix (STAR counts, log2 scale in the source table) ---------
  exp_count_raw <- fread(PATHS$star_counts)
  colnames(exp_count_raw)[1] <- "id"
  exp1 <- dplyr::inner_join(gene_infor, exp_count_raw, by = "id") %>%
    dplyr::filter(gene %in% pro_gene)
  exp2 <- exp1[, -1]
  exp3 <- as.data.frame(limma::avereps(exp2[, -1], ID = exp2$gene))
  exp4 <- exp3[rowSums(exp3) > 100, ]
  exp5 <- as.data.frame(apply(exp4, 2, function(x) round(2^x - 1)))
  saveRDS(exp5, file.path(PREP_DIR, "UCEC_exp_count.rds"))

  # ---- 3. TPM matrix ----------------------------------------------------------
  exp_tpm_raw <- fread(PATHS$tpm)
  colnames(exp_tpm_raw)[1] <- "id"
  tpm1 <- dplyr::inner_join(gene_infor, exp_tpm_raw, by = "id") %>%
    dplyr::filter(gene %in% pro_gene)
  tpm2 <- tpm1[, -1]
  tpm3 <- as.data.frame(limma::avereps(tpm2[, -1], ID = tpm2$gene))
  saveRDS(tpm3, file.path(PREP_DIR, "UCEC_exp_tpm.rds"))

  # ---- 4. sample annotation (tumour / normal) --------------------------------
  sample_infor <- data.frame(sample = colnames(exp4)) %>%
    dplyr::filter(grepl("01A$|11A$", sample)) %>%
    dplyr::mutate(type = ifelse(grepl("01A$", sample), "tumor", "normal"),
                  type = factor(type, levels = c("tumor", "normal"))) %>%
    dplyr::arrange(type)
  fwrite(sample_infor, file.path(PREP_DIR, "sample_infor.csv"))

  # ---- 5. survival table (tumour samples only) --------------------------------
  sur_raw <- fread(PATHS$survival_raw)
  sur <- sur_raw %>% dplyr::filter(grepl("01A$", sample)) %>% dplyr::select(-`_PATIENT`)
  fwrite(sur, file.path(PREP_DIR, "UCEC_sur.csv"))

  # ---- 6. differential expression: tumour vs normal ---------------------------
  exp_tumour_normal <- exp5 %>% dplyr::select(sample_infor$sample)
  group_list <- factor(sample_infor$type)
  design <- model.matrix(~ 0 + group_list)
  rownames(design) <- colnames(exp_tumour_normal)
  colnames(design) <- levels(group_list)

  dge <- DGEList(counts = exp_tumour_normal, group = group_list)
  keep_gene <- rowSums(cpm(dge) > 1) >= 2
  dge <- dge[keep_gene, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge)
  dge <- estimateGLMCommonDisp(dge, design)
  dge <- estimateGLMTrendedDisp(dge, design)
  dge <- estimateGLMTagwiseDisp(dge, design)
  fit <- glmFit(dge, design)
  results <- glmLRT(fit, contrast = c(-1, 1))
  deg <- as.data.frame(topTags(results, n = nrow(dge)))
  deg$gene_name <- rownames(deg)
  deg_sig <- deg %>% dplyr::filter(abs(logFC) > DEG_LOGFC_CUTOFF, FDR < DEG_FDR_CUTOFF)
  fwrite(deg, file.path(PREP_DIR, "nrDEG_edgeR.csv"))
  fwrite(deg_sig, file.path(PREP_DIR, "nrDEG_edgeR_signif.csv"))

  # ---- 7. model input matrix: glycolysis DEGs in tumour samples ---------------
  gly_gene <- fread(PATHS$glycolysis_list)
  use_gene <- gly_gene %>% dplyr::filter(GLYCOLYSIS_gene %in% deg_sig$gene_name)
  tumour_samples <- grep("01A$", colnames(tpm3), value = TRUE)
  use_data <- tpm3[use_gene$GLYCOLYSIS_gene, tumour_samples, drop = FALSE]
  use_data <- as.data.frame(t(use_data))
  use_data$sample <- rownames(use_data)
  use_cox <- dplyr::inner_join(sur, use_data, by = "sample")
  saveRDS(use_cox, file.path(PREP_DIR, "use_cox.rds"))

  message("Data preparation finished; files written to ", PREP_DIR)

} else {
  message("Raw STAR matrices are not present in data/raw/ (expected large files); ",
          "skipping matrix-level preparation.")
  message("Pre-built tables in data/ are used by the downstream scripts.")
}

# ---- 8. univariate Cox for the 99 glycolysis-related DEGs ---------------------
# Uses the prepared (or shipped) use_cox matrix. Results are written to
# outputs/manuscript/data_prep/UniCoxSurvival.csv and the published 16-gene
# forest plot is drawn to outputs/manuscript/figures/figure1d_forest.pdf.
use_cox_path <- if (file.exists(file.path(PREP_DIR, "use_cox.rds"))) {
  file.path(PREP_DIR, "use_cox.rds")
} else {
  PATHS$use_cox
}
use_cox <- readRDS(use_cox_path)
td <- use_cox[, c(2, 3, 4:ncol(use_cox))]
out_result <- data.frame()
for (i in colnames(td[, 3:ncol(td)])) {
  fit_i <- coxph(survival::Surv(OS.time, OS) ~ td[, i], data = td)
  sm <- summary(fit_i)
  out_result <- rbind(out_result, data.frame(
    id = i,
    HR = sm$conf.int[, "exp(coef)"],
    L95CI = sm$conf.int[, "lower .95"],
    H95CI = sm$conf.int[, "upper .95"],
    pvalue = sm$coefficients[, "Pr(>|z|)"]
  ))
}
fwrite(out_result, file.path(PREP_DIR, "UniCoxSurvival.csv"))

sig_cox <- out_result %>% dplyr::filter(pvalue < 0.05) %>% dplyr::arrange(pvalue)
if (nrow(sig_cox) > 0) {
  p_forest_dat <- sig_cox %>%
    dplyr::mutate(label = sprintf("%s (HR %.2f, 95%% CI %.2f-%.2f)",
                                  id, HR, L95CI, H95CI),
                  label = factor(label, levels = rev(label)))
  p_forest <- ggplot(p_forest_dat, aes(x = HR, y = label)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey50") +
    geom_errorbar(aes(xmin = L95CI, xmax = H95CI), width = 0.25, orientation = "y",
                  colour = "#3C5488") +
    geom_point(size = 2.4, colour = "#E64B35") +
    scale_x_log10() +
    labs(x = "Hazard ratio (log scale)", y = NULL) +
    theme_pub() +
    theme(panel.grid.major.y = element_blank())
  ggsave(file.path(MAIN_FIG, "figure1d_forest.pdf"), p_forest,
         width = 7.5, height = max(4, 0.32 * nrow(sig_cox) + 1.2),
         device = cairo_pdf, limitsize = FALSE)
}

# ---- 9. transcription factors targeting CENPA --------------------------------
tf_path <- file.path(DATA_DIR, "annotation/TF-Target-information.txt")
if (file.exists(tf_path)) {
  tf <- fread(tf_path)
  cenpa_tf <- tf %>% dplyr::filter(target == "CENPA")
  fwrite(cenpa_tf, file.path(PREP_DIR, "CENPA_TF_targets.csv"))
} else if (file.exists(PATHS$cenpa_tf)) {
  message("TF-Target-information.txt not found; using data/result/CENPA_TF_targets.csv")
}
