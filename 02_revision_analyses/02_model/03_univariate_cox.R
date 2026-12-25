

if (!exists("PROJECT_ROOT")) source("config.R")
source(file.path(CODE_ROOT, "00_common.R"))

cohort <- fread(file.path(DIR_CACHE, "cohort.csv"))
use_cox <- as.data.table(readRDS(PATHS$use_cox))
setnames(use_cox, 1, "ID")
genes99 <- setdiff(colnames(use_cox), c("ID", "OS.time", "OS"))

train <- cohort[split == "train"]
X <- as.matrix(use_cox[, genes99, with = FALSE])
rownames(X) <- use_cox$ID

res <- rbindlist(lapply(genes99, function(g) {
  x_tr <- X[train$ID, g]
  mu <- mean(x_tr)
  s  <- sd(x_tr)
  dd <- data.table(OS_time = train$OS_time, OS = train$OS, x = (x_tr - mu) / s)
  fit <- coxph(Surv(OS_time, OS) ~ x, data = dd)
  sm <- summary(fit)
  data.table(gene = g,
             HR = unname(sm$conf.int[1, "exp(coef)"]),
             CI_low = unname(sm$conf.int[1, "lower .95"]),
             CI_high = unname(sm$conf.int[1, "upper .95"]),
             p = unname(sm$coefficients[1, "Pr(>|z|)"]),
             n = fit$n, events = fit$nevent)
}))
res[, q := p.adjust(p, "BH")]
res[, selected := as.integer(p < UNIVARIATE_P_CUTOFF)]
setorder(res, p)
res_out <- copy(res)
res_out[, `:=`(HR = round(HR, 3), CI_low = round(CI_low, 3), CI_high = round(CI_high, 3))]
fwrite(res_out, file.path(DIR_TABLES, "univariate_cox_training.csv"))

cand <- res[p < UNIVARIATE_P_CUTOFF, .(gene, HR = round(HR, 3), p = signif(p, 3))]
fwrite(cand, file.path(DIR_CACHE, "candidate_genes.csv"))

message(sprintf("Training split univariate Cox: %d genes tested; %d with nominal P < %.2f; %d with BH q < 0.05",
                nrow(res), nrow(cand), UNIVARIATE_P_CUTOFF, sum(res$q < 0.05)))
