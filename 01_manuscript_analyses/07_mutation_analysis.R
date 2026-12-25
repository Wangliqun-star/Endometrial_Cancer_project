
if (!exists("PROJECT_ROOT")) {
  if (!file.exists("config.R")) stop("Run scripts from the repository root.")
  source("config.R")
}
source(file.path(CODE_ROOT, "00_common.R"))

maf_ok <- file.exists(PATHS$maf)
if (!maf_ok) {
  raw_dir <- file.path(DATA_DIR, "raw/gdc_download_20250602_141100.442977")
  if (file.exists(PATHS$gdc_sheet) && dir.exists(raw_dir)) {
    suppressPackageStartupMessages({ library(dplyr) })
    sample_sheet <- fread(PATHS$gdc_sheet)
    maf <- NULL
    for (i in seq_len(nrow(sample_sheet))) {
      folder_name <- sample_sheet$`File ID`[i]
      file_name <- sample_sheet$`File Name`[i]
      d1 <- fread(file.path(raw_dir, folder_name, file_name), fill = FALSE)
      if (ncol(d1) != 2) maf <- rbind(maf, d1)
    }
    fwrite(maf, PATHS$maf)
    maf_ok <- TRUE
  }
}

if (!maf_ok) {
  message("Full MAF not found; skipping mutation landscape plots (Figure 5a-c).")
  message("See data/README.md for obtaining the TCGA-UCEC MAF from GDC.")
} else {
  suppressPackageStartupMessages({
    library(dplyr)
    library(maftools)
  })
  tcga_maf <- fread(PATHS$maf)
  risk <- fread(PATHS$risk_score)
  risk$group <- ifelse(risk$group == "high", "High Risk", "Low Risk")
  risk_group <- risk[, c("ID", "group")]
  high_ids <- risk_group$ID[risk_group$group == "High Risk"]
  low_ids <- risk_group$ID[risk_group$group == "Low Risk"]

  high_maf <- tcga_maf %>% dplyr::filter(substr(Tumor_Sample_Barcode, 1, 16) %in% high_ids)
  low_maf <- tcga_maf %>% dplyr::filter(substr(Tumor_Sample_Barcode, 1, 16) %in% low_ids)
  high_maf <- read.maf(maf = high_maf)
  low_maf <- read.maf(maf = low_maf)

  pdf(file.path(MAIN_FIG, "figure5a_maf_summary_high.pdf"), width = 10, height = 7)
  plotmafSummary(maf = high_maf, rmOutlier = TRUE, addStat = "median",
                 dashboard = TRUE, titvRaw = FALSE)
  dev.off()
  pdf(file.path(MAIN_FIG, "figure5a_maf_summary_low.pdf"), width = 10, height = 7)
  plotmafSummary(maf = low_maf, rmOutlier = TRUE, addStat = "median",
                 dashboard = TRUE, titvRaw = FALSE)
  dev.off()

  pdf(file.path(MAIN_FIG, "figure5b_oncoplot_high.pdf"), width = 12, height = 7)
  oncoplot(maf = high_maf, titleText = "High Risk Group")
  dev.off()
  pdf(file.path(MAIN_FIG, "figure5b_oncoplot_low.pdf"), width = 12, height = 7)
  oncoplot(maf = low_maf, titleText = "Low Risk Group")
  dev.off()

  pdf(file.path(MAIN_FIG, "figure5c_TMB_high.pdf"), width = 6, height = 5)
  tmb(maf = high_maf)
  title(main = "High Risk Group")
  dev.off()
  pdf(file.path(MAIN_FIG, "figure5c_TMB_low.pdf"), width = 6, height = 5)
  tmb(maf = low_maf)
  title(main = "Low Risk Group")
  dev.off()
}
