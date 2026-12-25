

if (!exists("PROJECT_ROOT")) source("config.R")
source(file.path(CODE_ROOT, "00_common.R"))
suppressPackageStartupMessages({
  library(Mime1)
  library(randomForestSRC)
  library(gbm)
})

cohort <- fread(file.path(DIR_CACHE, "cohort.csv"))
use_cox <- as.data.table(readRDS(PATHS$use_cox))
setnames(use_cox, 1, "ID")
cand <- fread(file.path(DIR_CACHE, "candidate_genes.csv"))$gene
stopifnot(length(cand) >= 2L)

train_ids <- cohort[split == "train"]$ID
test_ids  <- cohort[split == "test"]$ID

# ---- 1. Standardize candidate genes with training-cohort parameters -----------
X <- as.matrix(use_cox[, cand, with = FALSE])
rownames(X) <- use_cox$ID
train_rows <- match(train_ids, use_cox$ID)
mu  <- colMeans(X[train_rows, , drop = FALSE])
sdv <- apply(X[train_rows, , drop = FALSE], 2, sd)
Z <- sweep(sweep(X, 2, mu, "-"), 2, sdv, "/")

fwrite(data.table(gene = cand, train_mean = mu, train_sd = sdv),
       file.path(DIR_TABLES, "gene_standardization_parameters.csv"))

z_dt <- data.table(ID = use_cox$ID, OS.time = use_cox$OS_time, OS = use_cox$OS)
z_dt <- cbind(z_dt, as.data.table(Z))
z_dt <- z_dt[match(cohort$ID, z_dt$ID)]
split_vec <- cohort$split
train_list <- list(
  Dataset1 = as.data.frame(z_dt[split_vec == "train"]),
  Dataset2 = as.data.frame(z_dt[split_vec == "test"])
)

# ---- 2. 117 algorithm combinations (training split training, test split eval) --
res_all <- ML.Dev.Prog.Sig(
  train_data = train_list$Dataset1,
  list_train_vali_Data = train_list,
  candidate_genes = cand,
  unicox.filter.for.candi = FALSE,
  unicox_p_cutoff = UNIVARIATE_P_CUTOFF,
  mode = ML_MODE,
  nodesize = ML_NODESIZE,
  seed = ML_SEED,
  cores_for_parallel = ML_CORES
)
saveRDS(res_all, file.path(DIR_MODELS, "ml_117combinations.rds"))

ci <- as.data.table(res_all$Cindex.res)
cmp <- merge(ci[ID == "Dataset1", .(Model, C_index_train = Cindex)],
             ci[ID == "Dataset2", .(Model, C_index_test = Cindex)],
             by = "Model", all = TRUE)
cmp[, C_index_mean := (C_index_train + C_index_test) / 2]
setorder(cmp, -C_index_train, Model)
cmp[, rank_train := seq_len(.N)]
cmp[, rank_test := frank(-C_index_test, ties.method = "min")]
fwrite(cmp, file.path(DIR_TABLES, "model_comparison_117.csv"))

message(sprintf("Combinations evaluated: %d; top by training C-index: %s; final model used: %s",
                nrow(cmp), cmp$Model[1], FINAL_MODEL_NAME))
if (!identical(cmp$Model[1], FINAL_MODEL_NAME)) {
  message("NOTE: the top training C-index combination differs from FINAL_MODEL_NAME; ",
          "see model_comparison_117.csv before interpreting the final model.")
}
stopifnot(FINAL_MODEL_NAME %in% names(res_all$ml.res))

# ---- 3. Core-feature screen and seven-gene signature -------------------------
feat_res <- ML.Corefeature.Prog.Screen(
  InputMatrix = train_list$Dataset1,
  candidate_genes = cand,
  mode = CORE_SCREEN_MODE,
  seed = ML_SEED,
  nodesize = CORE_SCREEN_NODESIZE
)
feat_dt <- as.data.table(feat_res)
fwrite(feat_dt, file.path(DIR_TABLES, "feature_screen.csv"))

freq <- feat_dt[, .(n_selected = .N), by = .(gene = selected.fea)]
setorder(freq, -n_selected, gene)
freq[, rank := seq_len(.N)]
fwrite(freq, file.path(DIR_TABLES, "feature_screen_frequency.csv"))

sig_tab <- freq[rank <= N_SIGNATURE_GENES]
if (nrow(sig_tab) < N_SIGNATURE_GENES) {
  stop("Fewer genes than N_SIGNATURE_GENES were returned by the feature screen")
}
sig_genes <- sig_tab$gene
fwrite(sig_tab, file.path(DIR_TABLES, "signature_genes.csv"))

# ---- 4. Final RSF + GBM model fitted on the signature genes -------------------
# Mirrors the RSF + GBM combination in Mime1::ML.Dev.Prog.Sig: RSF with 100 trees
# and nodesize = ML_NODESIZE, variable selection by var.select(conservative="high"),
# then a Cox GBM (1000 trees, depth 3, minobs 10, shrinkage 0.001, 10-fold CV).
fit_rsf_gbm <- function(train_df, genes, seed, nodesize, cores = 1L) {
  d <- as.data.frame(train_df)[, c("OS.time", "OS", genes)]
  set.seed(seed)
  rf <- rfsrc(Surv(OS.time, OS) ~ ., data = d,
              ntree = 100, nodesize = nodesize, splitrule = "logrank",
              importance = TRUE, proximity = TRUE, forest = TRUE, seed = seed)
  rid <- var.select(object = rf, conservative = "high")$topvars
  if (length(rid) < 2) stop("RSF variable selection retained fewer than two genes")

  d2 <- d[, c("OS.time", "OS", rid)]
  set.seed(seed)
  gb <- gbm(Surv(OS.time, OS) ~ ., data = d2, distribution = "coxph",
            n.trees = 1000, interaction.depth = 3, n.minobsinnode = 10,
            shrinkage = 0.001, cv.folds = 10, n.cores = cores)
  best <- which.min(gb$cv.error)
  set.seed(seed)
  gb <- gbm(Surv(OS.time, OS) ~ ., data = d2, distribution = "coxph",
            n.trees = best, interaction.depth = 3, n.minobsinnode = 10,
            shrinkage = 0.001, cv.folds = 10, n.cores = cores)

  list(fit = gb, best_trees = best, genes_input = genes,
       genes_selected = rid, rsf = rf, seed = seed, nodesize = nodesize)
}

final_model <- fit_rsf_gbm(train_list$Dataset1, sig_genes, ML_SEED, ML_NODESIZE, ML_CORES)
saveRDS(final_model, file.path(DIR_MODELS, "final_model_rsf_gbm.rds"))

predict_rs <- function(model, Zmat) {
  nd <- as.data.frame(Zmat[, model$genes_selected, drop = FALSE])
  as.numeric(predict(model$fit, newdata = nd, n.trees = model$best_trees, type = "link"))
}
rs_train <- predict_rs(final_model, Z[train_ids, , drop = FALSE])
rs_test  <- predict_rs(final_model, Z[test_ids, , drop = FALSE])

# ---- 5. Risk score, cutoff and risk group ------------------------------------
risk <- rbind(data.table(ID = train_ids, RS = rs_train),
              data.table(ID = test_ids, RS = rs_test))
analysis <- copy(cohort)
analysis[, RS := risk$RS[match(ID, risk$ID)]]
stopifnot(!anyNA(analysis$RS))

cut_train <- median(analysis[split == "train"]$RS)
analysis[, group := ifelse(RS > cut_train, "High", "Low")]
analysis[, cutoff_train := cut_train]
setcolorder(analysis, c("ID", "split", "OS_time", "OS", "RS", "group",
                        "cutoff_train", "age", "stage", "histology"))
fwrite(analysis, file.path(DIR_CACHE, "analysis_cohort.csv"))

ci_tr <- cindex_ci(analysis[split == "train"]$OS_time, analysis[split == "train"]$OS,
                   analysis[split == "train"]$RS)
ci_te <- cindex_ci(analysis[split == "test"]$OS_time, analysis[split == "test"]$OS,
                   analysis[split == "test"]$RS)

model_summary <- data.table(
  item = c("Candidate genes (training univariate Cox, P < 0.05)",
           "Candidate genes", "Final algorithm combination",
           "Signature genes (core-feature screen)",
           "Genes retained by the RSF step in the final model",
           "Risk score cutoff (training median)",
           "Training: n / deaths / C-index (95% CI)",
           "Internal test: n / deaths / C-index (95% CI)"),
  value = c(length(cand), paste(cand, collapse = ", "), FINAL_MODEL_NAME,
            paste(sig_genes, collapse = ", "),
            paste(final_model$genes_selected, collapse = ", "),
            sprintf("%.4f", cut_train),
            sprintf("%d / %d / %.3f (%.3f-%.3f)", sum(analysis$split == "train"),
                    sum(analysis$OS[analysis$split == "train"]),
                    ci_tr["est"], ci_tr["lo"], ci_tr["hi"]),
            sprintf("%d / %d / %.3f (%.3f-%.3f)", sum(analysis$split == "test"),
                    sum(analysis$OS[analysis$split == "test"]),
                    ci_te["est"], ci_te["lo"], ci_te["hi"]))
)
fwrite(model_summary, file.path(DIR_TABLES, "final_model_summary.csv"))
print(model_summary)

message("Module 04 finished: signature genes = ", paste(sig_genes, collapse = ", "))
