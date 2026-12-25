

PROJECT_ROOT <- "."
CODE_ROOT    <- "."

DATA_DIR  <- file.path(PROJECT_ROOT, "data")
OUT_ROOT  <- file.path(PROJECT_ROOT, "outputs")
MODEL_DIR <- file.path(PROJECT_ROOT, "models")

# ---- Output directories: revised pipeline (02_revision_analyses) -------------
DIR_CACHE   <- file.path(OUT_ROOT, "revision", "cache")
DIR_TABLES  <- file.path(OUT_ROOT, "revision", "tables")
DIR_FIGURES <- file.path(OUT_ROOT, "revision", "figures")
DIR_FIG_PNG <- file.path(OUT_ROOT, "revision", "figures_png")
DIR_MODELS  <- MODEL_DIR

# ---- Output directories: manuscript analyses (01_manuscript_analyses) --------
MAIN_OUT <- file.path(OUT_ROOT, "manuscript")
MAIN_FIG <- file.path(MAIN_OUT, "figures")
MAIN_TAB <- file.path(MAIN_OUT, "tables")

for (d in c(DIR_CACHE, DIR_TABLES, DIR_FIGURES, DIR_FIG_PNG,
            MAIN_FIG, MAIN_TAB, MODEL_DIR)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}


PATHS <- list(
  # raw public data
  clinical        = file.path(DATA_DIR, "raw/TCGA-UCEC.clinical.tsv.gz"),
  survival_raw    = file.path(DATA_DIR, "raw/TCGA-UCEC.survival.tsv.gz"),
  gdc_sheet       = file.path(DATA_DIR, "raw/gdc_sample_sheet.2025-06-02.tsv"),
  tpm             = file.path(DATA_DIR, "raw/TCGA-UCEC.star_tpm.tsv.gz"),
  star_counts     = file.path(DATA_DIR, "raw/TCGA-UCEC.star_counts.tsv.gz"),
  maf             = file.path(DATA_DIR, "use_data/tcga_ucec_maf.maf"),
  maf_minimal     = file.path(DATA_DIR, "use_data/tcga_ucec_maf_minimal.csv.gz"),
  # annotation
  probemap        = file.path(DATA_DIR, "annotation/gencode.v36.annotation.gtf.gene.probemap"),
  gene_type       = file.path(DATA_DIR, "annotation/gene_type.csv"),
  glycolysis_list = file.path(DATA_DIR, "annotation/gly_gene_list.csv"),
  glycolysis_kegg = file.path(DATA_DIR, "annotation/glycolysis_genelist.csv"),
  gmt             = file.path(DATA_DIR, "annotation/h.all.v2024.1.Hs.symbols.gmt"),
  # prepared expression and phenotype tables
  sample_info     = file.path(DATA_DIR, "use_data/sample_infor.csv"),
  surv            = file.path(DATA_DIR, "use_data/UCEC_sur.csv"),
  use_cox         = file.path(DATA_DIR, "use_data/cox_data/use_cox.rds"),
  expr_subset     = file.path(DATA_DIR, "use_data/expression_subset.csv"),
  expr_gly99      = file.path(DATA_DIR, "use_data/expression_glycolysis99_all.csv"),
  selected_expr   = file.path(DATA_DIR, "use_data/selected_gene_expression.csv"),
  immune          = file.path(DATA_DIR, "use_data/cibersort_tcga.csv"),
  # differential expression and univariate Cox results
  deg_table       = file.path(DATA_DIR, "result/nrDEG_edgeR.csv"),
  deg_signif      = file.path(DATA_DIR, "result/nrDEG_edgeR_signif.csv"),
  unicox          = file.path(DATA_DIR, "result/cox_result/UniCoxSurvival.csv"),
  risk_score      = file.path(DATA_DIR, "result/model_result/risk_score.csv"),
  cenpa_tf        = file.path(DATA_DIR, "result/CENPA_TF_targets.csv"),
  nomo_data       = file.path(DATA_DIR, "result/nomo_data.rds"),
  # risk-group analyses
  rg_deg          = file.path(DATA_DIR, "result/risk_group/nrDEG_high_vs_low.csv"),
  rg_deg_signif   = file.path(DATA_DIR, "result/risk_group/nrDEG_high_vs_low_signif.csv"),
  gsea_rds        = file.path(DATA_DIR, "result/risk_group/GSEA_result.rds"),
  gsea_csv        = file.path(DATA_DIR, "result/risk_group/GSEA_result.csv"),
  go_csv          = file.path(DATA_DIR, "result/risk_group/GO_result.csv"),
  drug            = file.path(DATA_DIR, "drug/DrugPredictions.csv"),
  # external cohort
  cptac_dir       = file.path(DATA_DIR, "external/CPTAC-UCEC")
)

# ---- Cohort construction ------------------------------------------------------
# DEG definition: tumour vs normal endometrium, edgeR (abs(logFC) > 1, FDR < 0.05)
DEG_LOGFC_CUTOFF <- 1
DEG_FDR_CUTOFF   <- 0.05
# Random split performed before any feature selection (revised pipeline)
TRAIN_FRACTION   <- 0.5
SPLIT_SEED       <- 123L

# ---- Univariate Cox screening (training split only, revised pipeline) --------
UNIVARIATE_P_CUTOFF <- 0.05

# ---- Machine-learning model (revised pipeline) --------------------------------
ML_MODE              <- "all"              # 117 algorithm combinations (Mime1)
ML_SEED              <- 5201314L           # seed passed to Mime1 / model fitting
ML_NODESIZE          <- 5L                 # RSF nodesize used for model fitting
ML_CORES             <- 1L                 # cores for the GBM cross-validation step
CORE_SCREEN_MODE     <- "all_without_SVM"  # feature screen across algorithms
CORE_SCREEN_NODESIZE <- 1L                 # as in the original feature-screen call
N_SIGNATURE_GENES    <- 7L                 # seven-gene signature
FINAL_MODEL_NAME     <- "RSF + GBM"        # reported optimal combination

# ---- Original manuscript model (01_manuscript_analyses/03_model_development.R)
LEGACY_SPLIT_FRACTION <- 0.5
LEGACY_SPLIT_SEED     <- 123L
LEGACY_RISK_MODEL     <- "StepCox[forward] + plsRcox"

# ---- Expression standardization and risk groups ------------------------------
# Candidate genes are z-scored with the training-cohort mean and SD before model
# fitting; the same parameters are applied to the internal test split. Genes are
# z-scored within the external cohort before the frozen model is applied.
# The high/low cutoff is the median of the training-cohort risk score and is
# kept fixed for the internal test split and the external cohort.

# ---- Figure export ------------------------------------------------------------
EXPORT_PNG <- TRUE
PNG_DPI    <- 300
