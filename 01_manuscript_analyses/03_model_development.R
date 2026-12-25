

if (!exists("PROJECT_ROOT")) {
  if (!file.exists("config.R")) stop("Run scripts from the repository root.")
  source("config.R")
}
source(file.path(CODE_ROOT, "00_common.R"))
suppressPackageStartupMessages({
  library(dplyr)
  library(Mime1)
})

if (!requireNamespace("Mime1", quietly = TRUE)) {
  stop("Package Mime1 is required (https://github.com/l-magnificence/Mime).")
}

use_data <- readRDS(PATHS$use_cox)
colnames(use_data)[1] <- "ID"
cox_result <- fread(PATHS$unicox)
geneList <- cox_result %>% dplyr::filter(pvalue < 0.05) %>% dplyr::pull(id)

# ---- 1. original training / validation split --------------------------------
set.seed(LEGACY_SPLIT_SEED)
split_index <- sample(1:nrow(use_data), size = LEGACY_SPLIT_FRACTION * nrow(use_data))
test_data1 <- use_data[split_index, ]
test_data2 <- use_data[-split_index, ]
use_list <- list(Dataset1 = test_data1, Dataset2 = test_data2)

# ---- 2. 117 model combinations -----------------------------------------------
res <- ML.Dev.Prog.Sig(
  train_data = use_list$Dataset1,
  list_train_vali_Data = use_list,
  unicox.filter.for.candi = FALSE,
  unicox_p_cutoff = UNIVARIATE_P_CUTOFF,
  candidate_genes = geneList,
  mode = ML_MODE, nodesize = ML_NODESIZE, seed = ML_SEED,
  cores_for_parallel = ML_CORES
)
saveRDS(res, file.path(MODEL_DIR, "model_mime1_all117.rds"))

# ---- 3. model comparison panels (Figure 2) ------------------------------------
pdf(file.path(MAIN_FIG, "figure2a_model_comparison.pdf"), width = 8, height = 6)
cindex_dis_all(res, validate_set = names(use_list)[-1],
               order = names(use_list), width = 0.35)
dev.off()

pdf(file.path(MAIN_FIG, "figure2c_cindex_selected_model.pdf"), width = 6, height = 5)
cindex_dis_select(res, model = FINAL_MODEL_NAME, order = rev(names(use_list)))
dev.off()

# ---- 4. risk score of the originally reported model ---------------------------
rs_model <- res$riskscore[[LEGACY_RISK_MODEL]]
risk_score <- rbind(rs_model$Dataset1, rs_model$Dataset2)
risk_score$group <- ifelse(risk_score$RS > median(risk_score$RS), "high", "low")
fwrite(risk_score, file.path(MAIN_TAB, "risk_score_original.csv"))

# ---- 5. Kaplan-Meier curves (Figure 2e) ---------------------------------------
survplot <- vector("list", 2)
survplot[[1]] <- rs_sur(res, model_name = FINAL_MODEL_NAME, dataset = names(use_list)[1],
                        median.line = "none", cutoff = 0.5, conf.int = FALSE,
                        xlab = "Day", pval.coord = c(200, 0.2))
survplot[[2]] <- rs_sur(res, model_name = FINAL_MODEL_NAME, dataset = names(use_list)[2],
                        median.line = "none", cutoff = 0.5, conf.int = FALSE,
                        xlab = "Day", pval.coord = c(1000, 0.2))
pdf(file.path(MAIN_FIG, "figure2e_KM.pdf"), width = 10, height = 5)
print(aplot::plot_list(gglist = survplot, ncol = 2))
dev.off()

# ---- 6. time-dependent AUC and ROC curves (Figure 2b, 2d) ---------------------
all.auc.1y <- cal_AUC_ml_res(res.by.ML.Dev.Prog.Sig = res,
                             train_data = use_list[["Dataset1"]],
                             inputmatrix.list = use_list, mode = "all",
                             AUC_time = 1, auc_cal_method = "KM")
all.auc.3y <- cal_AUC_ml_res(res.by.ML.Dev.Prog.Sig = res,
                             train_data = use_list[["Dataset1"]],
                             inputmatrix.list = use_list, mode = "all",
                             AUC_time = 3, auc_cal_method = "KM")
all.auc.5y <- cal_AUC_ml_res(res.by.ML.Dev.Prog.Sig = res,
                             train_data = use_list[["Dataset1"]],
                             inputmatrix.list = use_list, mode = "all",
                             AUC_time = 5, auc_cal_method = "KM")

pdf(file.path(MAIN_FIG, "figure2d_roc_5year.pdf"), width = 6, height = 6)
roc_vis(all.auc.5y, model_name = FINAL_MODEL_NAME,
        dataset_col = c("blue", "red"), dataset = names(use_list),
        order = names(use_list), anno_position = c(0.65, 0.25), year = 5)
dev.off()

pdf(file.path(MAIN_FIG, "figure2b_time_AUC.pdf"), width = 7, height = 5)
auc_dis_select(list(all.auc.1y, all.auc.3y, all.auc.5y),
               model_name = FINAL_MODEL_NAME, dataset = names(use_list),
               order = rev(names(use_list)), year = c(1, 3, 5))
dev.off()

# ---- 7. comparison with published signatures ----------------------------------
rs.glioma.lgg.gbm <- cal_RS_pre.prog.sig(use_your_own_collected_sig = FALSE,
                                         type.sig = c("LGG", "GBM", "Glioma"),
                                         list_input_data = use_list)
pdf(file.path(MAIN_FIG, "figureS_published_signature_HR.pdf"), width = 6, height = 5)
HR_com(rs.glioma.lgg.gbm, res, model_name = FINAL_MODEL_NAME,
       dataset = names(use_list), type = "categorical")
dev.off()

cc.glioma.lgg.gbm <- cal_cindex_pre.prog.sig(use_your_own_collected_sig = FALSE,
                                             type.sig = c("Glioma", "LGG", "GBM"),
                                             list_input_data = use_list)
pdf(file.path(MAIN_FIG, "figureS_published_signature_Cindex.pdf"), width = 6, height = 5)
cindex_comp(cc.glioma.lgg.gbm, res, model_name = FINAL_MODEL_NAME,
            dataset = names(use_list))
dev.off()

# ---- 8. core-feature screening and seven-gene signature (Figure 6d) ------------
res.feature.all <- ML.Corefeature.Prog.Screen(
  InputMatrix = use_list$Dataset1,
  candidate_genes = geneList,
  mode = CORE_SCREEN_MODE,
  nodesize = CORE_SCREEN_NODESIZE,
  seed = ML_SEED
)
fwrite(res.feature.all, file.path(MODEL_DIR, "top_gene.csv"))
pdf(file.path(MAIN_FIG, "figure6d_screening_frequency.pdf"), width = 7, height = 5)
print(core_feature_rank(res.feature.all, top = N_SIGNATURE_GENES))
dev.off()

# ---- 9. CENPA survival in the two original datasets --------------------------
cenpa_km <- vector("list", 2)
for (i in 1:2) {
  cenpa_km[[i]] <- core_feature_sur(
    "CENPA", InputMatrix = use_list[[i]], dataset = names(use_list)[i],
    median.line = "none", cutoff = 0.5, conf.int = FALSE,
    xlab = "Day", pval.coord = c(1000, 0.9)
  )
}
pdf(file.path(MAIN_FIG, "figureS_CENPA_core_KM.pdf"), width = 10, height = 5)
print(aplot::plot_list(gglist = cenpa_km, ncol = 2))
dev.off()
