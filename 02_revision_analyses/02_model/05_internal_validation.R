
if (!exists("PROJECT_ROOT")) source("config.R")
source(file.path(CODE_ROOT, "00_common.R"))
suppressPackageStartupMessages(library(timeROC))

dat <- read_analysis_cohort()
cut_train <- dat$cutoff_train[1]

rows <- list()
auc_rows <- list()
for (sp in c("train", "test")) {
  d <- dat[split == sp]
  ci <- cindex_ci(d$OS_time, d$OS, d$RS)

  fit <- coxph(Surv(OS_time, OS) ~ scale(RS), data = d)
  sm <- summary(fit)

  grp <- ifelse(d$RS > cut_train, "High", "Low")
  sd_fit <- survdiff(Surv(OS_time, OS) ~ factor(grp, levels = c("Low", "High")), data = d)
  lr_p <- pchisq(unname(sd_fit$chisq), df = 1, lower.tail = FALSE)

  rows[[length(rows) + 1]] <- data.table(
    split = sp, n = nrow(d), events = sum(d$OS), cutoff = cut_train,
    n_high = sum(grp == "High"), n_low = sum(grp == "Low"),
    c_index = ci["est"], c_index_low = ci["lo"], c_index_high = ci["hi"],
    hr_per_sd = unname(sm$conf.int[1, "exp(coef)"]),
    hr_low = unname(sm$conf.int[1, "lower .95"]),
    hr_high = unname(sm$conf.int[1, "upper .95"]),
    hr_p = unname(sm$coefficients[1, "Pr(>|z|)"]),
    logrank_p = lr_p
  )

  ta <- tryCatch(
    time_auc_ci(d$OS_time / 365.25, d$OS, d$RS, c(1, 3, 5)),
    error = function(e) data.table(time = c(1, 3, 5), auc = NA_real_, lo = NA_real_, hi = NA_real_)
  )
  ta[, split := sp]
  auc_rows[[length(auc_rows) + 1]] <- ta

  km_pdf(data.table(OS_time = d$OS_time, OS = d$OS, grp = grp),
         if (sp == "train") {
           "Training set: overall survival (training-median cutoff)"
         } else {
           "Internal test subset with frozen training-median cutoff"
         },
         file.path(DIR_FIGURES, "internal", sprintf("km_%s.pdf", sp)))
}

metrics <- rbindlist(rows)
metrics[, `:=`(c_index = round(c_index, 3), c_index_low = round(c_index_low, 3),
               c_index_high = round(c_index_high, 3), hr_per_sd = round(hr_per_sd, 3),
               hr_low = round(hr_low, 3), hr_high = round(hr_high, 3),
               hr_p = signif(hr_p, 3), logrank_p = signif(logrank_p, 3), cutoff = round(cutoff, 4))]
fwrite(metrics, file.path(DIR_TABLES, "internal_validation_metrics.csv"))
print(metrics)

auc_tab <- rbindlist(auc_rows)
auc_tab[, `:=`(auc = round(auc, 3), lo = round(lo, 3), hi = round(hi, 3))]
setcolorder(auc_tab, c("split", "time", "auc", "lo", "hi"))
fwrite(auc_tab, file.path(DIR_TABLES, "internal_time_AUC.csv"))
print(auc_tab)
