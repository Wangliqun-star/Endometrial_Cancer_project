

if (!exists("PROJECT_ROOT")) source("config.R")
source(file.path(CODE_ROOT, "00_common.R"))

cohort <- fread(file.path(DIR_CACHE, "cohort.csv"))
use_cox <- as.data.table(readRDS(PATHS$use_cox))
setnames(use_cox, 1, "ID")
genes99 <- setdiff(colnames(use_cox), c("ID", "OS.time", "OS"))
sig_genes <- fread(file.path(DIR_TABLES, "signature_genes.csv"))$gene

X <- as.matrix(use_cox[, genes99, with = FALSE])
rownames(X) <- use_cox$ID
all_idx <- rep(TRUE, nrow(cohort))
train_idx <- cohort$split == "train"

gene_cox <- function(g, idx) {
  x <- as.numeric(scale(X[cohort$ID[idx], g]))
  dd <- data.table(t = cohort$OS_time[idx], e = cohort$OS[idx], x = x)
  s <- summary(coxph(Surv(t, e) ~ x, data = dd))
  list(HR = unname(s$conf.int[1, "exp(coef)"]), p = unname(s$coefficients[1, "Pr(>|z|)"]))
}

res <- rbindlist(lapply(genes99, function(g) {
  f_all <- gene_cox(g, all_idx)
  f_tr  <- gene_cox(g, train_idx)
  data.table(gene = g,
             HR_full = f_all$HR, p_full = f_all$p,
             HR_train = f_tr$HR, p_train = f_tr$p)
}))
res[, `:=`(q_full = p.adjust(p_full, "BH"), q_train = p.adjust(p_train, "BH"))]
res[, `:=`(sig_full = as.integer(p_full < UNIVARIATE_P_CUTOFF),
           sig_train = as.integer(p_train < UNIVARIATE_P_CUTOFF))]
setorder(res, p_full)
res[, `:=`(HR_full = round(HR_full, 3), HR_train = round(HR_train, 3),
           p_full = signif(p_full, 3), q_full = signif(q_full, 3),
           p_train = signif(p_train, 3), q_train = signif(q_train, 3))]
fwrite(res, file.path(DIR_TABLES, "N4_rescreen_results.csv"))

sig_full <- res[sig_full == 1]$gene
sig_train <- res[sig_train == 1]$gene
summ <- data.table(
  full_cohort = sprintf("n=%d, events=%d", sum(all_idx), sum(cohort$OS[all_idx])),
  training_split = sprintf("n=%d, events=%d", sum(train_idx), sum(cohort$OS[train_idx])),
  n_sig_full = length(sig_full),
  n_sig_train = length(sig_train),
  n_overlap = length(intersect(sig_full, sig_train)),
  sig_train = paste(sort(sig_train), collapse = ","),
  lost_in_train = paste(sort(setdiff(sig_full, sig_train)), collapse = ","),
  seven_sig_train = paste(sort(intersect(sig_genes, sig_train)), collapse = ","),
  seven_lost = paste(sort(setdiff(sig_genes, sig_train)), collapse = ",")
)
fwrite(summ, file.path(DIR_TABLES, "N4_rescreen_summary.csv"))
print(summ)
