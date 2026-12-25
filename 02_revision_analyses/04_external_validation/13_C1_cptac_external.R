
if (!exists("PROJECT_ROOT")) source("config.R")
source(file.path(CODE_ROOT, "00_common.R"))
suppressPackageStartupMessages({
  library(timeROC)
  library(gbm)
})

CPTAC <- PATHS$cptac_dir
OUT_FIG <- file.path(DIR_FIGURES, "C1_CPTAC")
dir.create(OUT_FIG, showWarnings = FALSE, recursive = TRUE)

dat <- read_analysis_cohort()
final <- readRDS(file.path(DIR_MODELS, "final_model_rsf_gbm.rds"))
genes_in <- final$genes_input
genes_used <- final$genes_selected

# ---- 1. CPTAC expression, within-cohort z-score and risk score ----------------
cp <- fread(file.path(CPTAC, "cptac_16gene_expr.csv"))
stopifnot(all(genes_in %in% names(cp)))
Xcp <- as.matrix(cp[, genes_in, with = FALSE])
rownames(Xcp) <- cp$sample_id
stopifnot(!anyNA(Xcp))
Zcp <- scale(Xcp)                       # within-cohort z-score (95 samples)
rs_cp <- as.numeric(predict(final$fit,
                            newdata = as.data.frame(Zcp[, genes_used, drop = FALSE]),
                            n.trees = final$best_trees, type = "link"))
names(rs_cp) <- rownames(Xcp)

# ---- 2. Merge with survival and clinical annotation ---------------------------
surv <- fread(file.path(CPTAC, "ucec_surv.csv"))
meta <- fread(file.path(CPTAC, "ucec_meta.txt"))[case_id != "data_type"]
meta[, `:=`(age = suppressWarnings(as.numeric(Age)),
            stage = trimws(Stage), grade = trimws(Histologic_Grade))]

d <- data.table(sample_id = names(rs_cp), RS = rs_cp)
d <- merge(d, surv, by.x = "sample_id", by.y = "case_id", all.x = TRUE)
d <- merge(d, meta[, .(sample_id = case_id, age, stage, grade)], by = "sample_id", all.x = TRUE)
d <- d[!is.na(OS_days)]
d[, `:=`(OS_time = as.numeric(OS_days), OS = as.integer(OS_event),
         RS_z = as.numeric(scale(RS)), age10 = age / 10,
         stage_bin = factor(ifelse(stage %in% c("Stage III", "Stage IV"),
                                   "Advanced (III-IV)", "Early (I-II)"),
                            levels = c("Early (I-II)", "Advanced (III-IV)")),
         grade_bin = factor(ifelse(grepl("^G3", grade), "G3", "G1-2"),
                            levels = c("G1-2", "G3")))]
d[, group := ifelse(RS > median(RS), "High", "Low")]
d[, g_high := as.integer(group == "High")]
stopifnot(nrow(d) == 94, !anyNA(d$age), !anyNA(d$stage_bin), !anyNA(d$grade_bin))

fwrite(d[, .(sample_id, RS, RS_z, group, OS_time, OS, age, stage, grade)],
       file.path(DIR_TABLES, "C1_cptac_scores.csv"))

cat("CPTAC cohort: n =", nrow(d), " OS events =", sum(d$OS), "\n")
print(summary(d$RS))

q <- function(x) sprintf("%.1f (%.1f-%.1f)", median(x), quantile(x, 0.25), quantile(x, 0.75))
coh <- data.table(
  item = c("RNA-seq samples with expression", "Samples with OS follow-up",
           "Deaths", "Age, median (IQR)", "FIGO stage I / II / III / IV",
           "Grade G1 / G2 / G3"),
  value = c(nrow(cp), nrow(d), sum(d$OS), q(d$age),
            sprintf("%d / %d / %d / %d", sum(d$stage == "Stage I"), sum(d$stage == "Stage II"),
                    sum(d$stage == "Stage III"), sum(d$stage == "Stage IV")),
            sprintf("%d / %d / %d", sum(grepl("^G1", d$grade)), sum(grepl("^G2", d$grade)),
                    sum(grepl("^G3", d$grade))))
)
fwrite(coh, file.path(DIR_TABLES, "C1_cptac_cohort.csv"))
print(coh)

# ---- 3. Survival statistics ---------------------------------------------------
cox_extract <- function(dat, time_col, event_col, rhs, target = "RS_z") {
  fml <- as.formula(sprintf("Surv(%s, %s) ~ %s", time_col, event_col, rhs))
  fit <- coxph(fml, data = dat)
  s <- summary(fit)
  c(HR = unname(s$conf.int[target, "exp(coef)"]),
    lo = unname(s$conf.int[target, "lower .95"]),
    hi = unname(s$conf.int[target, "upper .95"]),
    p = unname(s$coefficients[target, "Pr(>|z|)"]),
    n = fit$n, ev = fit$nevent)
}

rows <- list()
add_row <- function(endpoint, metric, comparison, est, lo, hi, p, n, ev) {
  data.table(endpoint = endpoint, metric = metric, comparison = comparison,
             estimate = round(est, 3), CI_low = round(lo, 3), CI_high = round(hi, 3),
             p = signif(p, 3), n = n, events = ev)
}

tt <- d$OS_time
ee <- d$OS
ci <- cindex_ci(tt, ee, d$RS)
rows[[length(rows) + 1]] <- add_row("OS", "Harrell C-index", "Frozen risk score",
                                    ci["est"], ci["lo"], ci["hi"], NA, nrow(d), sum(ee))
u <- cox_extract(d, "OS_time", "OS", "RS_z")
rows[[length(rows) + 1]] <- add_row("OS", "Cox HR per 1 SD", "Univariable",
                                    u["HR"], u["lo"], u["hi"], u["p"], u["n"], u["ev"])
a <- cox_extract(d, "OS_time", "OS", "RS_z + age10 + stage_bin")
rows[[length(rows) + 1]] <- add_row("OS", "Cox HR per 1 SD", "Adjusted for age and stage",
                                    a["HR"], a["lo"], a["hi"], a["p"], a["n"], a["ev"])
sd_fit <- survdiff(Surv(OS_time, OS) ~ g_high, data = d)
lr_p <- pchisq(unname(sd_fit$chisq), df = 1, lower.tail = FALSE)
gm <- cox_extract(d, "OS_time", "OS", "g_high", target = "g_high")
rows[[length(rows) + 1]] <- add_row("OS", "Median split (High vs Low)",
                                    sprintf("log-rank P; cut = %.3f", median(d$RS)),
                                    gm["HR"], gm["lo"], gm["hi"], lr_p, gm["n"], gm["ev"])
auc <- tryCatch({
  ta <- time_auc_ci(tt / 365.25, ee, d$RS, 2)
  add_row("OS", "2-year time-dependent AUC", "Exploratory",
          ta$auc[1], ta$lo[1], ta$hi[1], NA, nrow(d), sum(ee))
}, error = function(e) NULL)
if (!is.null(auc)) rows[[length(rows) + 1]] <- auc
res <- rbindlist(rows)
fwrite(res, file.path(DIR_TABLES, "C1_cptac_validation.csv"))
print(res)

# ---- 4. Risk score and clinicopathological features ---------------------------
stage_num <- as.integer(factor(d$stage, levels = c("Stage I", "Stage II", "Stage III", "Stage IV")))
w_stage <- wilcox.test(d$RS[d$stage_bin == "Advanced (III-IV)"],
                       d$RS[d$stage_bin == "Early (I-II)"], exact = FALSE)
w_grade <- wilcox.test(d$RS[d$grade_bin == "G3"], d$RS[d$grade_bin == "G1-2"], exact = FALSE)
ct <- suppressWarnings(cor.test(d$RS, stage_num, method = "spearman", exact = FALSE))
clin <- data.table(
  test = c("RS vs stage ordinal (Spearman)", "RS advanced (III-IV) vs early (I-II) (Wilcoxon)",
           "RS grade G3 vs G1-2 (Wilcoxon)"),
  n = nrow(d),
  stat = c(sprintf("rho = %.3f", unname(ct$estimate)), "median difference", "median difference"),
  p = signif(c(ct$p.value, w_stage$p.value, w_grade$p.value), 3),
  note = c(sprintf("median RS: early %.3f, advanced %.3f",
                   median(d$RS[d$stage_bin == "Early (I-II)"]),
                   median(d$RS[d$stage_bin == "Advanced (III-IV)"])), "", "")
)
fwrite(clin, file.path(DIR_TABLES, "C1_cptac_clinical.csv"))
print(clin)

# ---- 5. C-index comparison: TCGA (all / training / internal test) vs CPTAC ----
ci_all <- cindex_ci(dat$OS_time, dat$OS, dat$RS)
ci_tr  <- cindex_ci(dat[split == "train"]$OS_time, dat[split == "train"]$OS, dat[split == "train"]$RS)
ci_te  <- cindex_ci(dat[split == "test"]$OS_time, dat[split == "test"]$OS, dat[split == "test"]$RS)
ci_cp  <- cindex_ci(d$OS_time, d$OS, d$RS)
cmp <- data.table(
  cohort = c("TCGA-UCEC (all)", "TCGA-UCEC training", "TCGA-UCEC internal test", "CPTAC-UCEC (external)"),
  n = c(nrow(dat), sum(dat$split == "train"), sum(dat$split == "test"), nrow(d)),
  events = c(sum(dat$OS), sum(dat$OS[dat$split == "train"]),
             sum(dat$OS[dat$split == "test"]), sum(d$OS)),
  C_index = round(c(ci_all["est"], ci_tr["est"], ci_te["est"], ci_cp["est"]), 3),
  CI_low = round(c(ci_all["lo"], ci_tr["lo"], ci_te["lo"], ci_cp["lo"]), 3),
  CI_high = round(c(ci_all["hi"], ci_tr["hi"], ci_te["hi"], ci_cp["hi"]), 3)
)
fwrite(cmp, file.path(DIR_TABLES, "C1_cindex_comparison.csv"))
print(cmp)

# ---- 6. Figures ----------------------------------------------------------------
# 6.1 Kaplan-Meier: CPTAC median risk score cutoff (display only)
km_pdf(data.table(OS_time = d$OS_time, OS = d$OS, grp = d$group),
       "CPTAC-UCEC external evaluation: overall survival",
       file.path(OUT_FIG, "km_OS_median_split.pdf"), width = 7.2,
       ylab = "Overall survival",
       pval_label = sprintf("log-rank P = %.2f", lr_p))

# 6.2 Forest plot: univariable and adjusted HR per 1 SD
forest_items <- res[metric == "Cox HR per 1 SD"]
forest_pdf(data.table(label = forest_items$comparison, hr = forest_items$estimate,
                      lo = forest_items$CI_low, hi = forest_items$CI_high, p = forest_items$p),
           "CPTAC-UCEC external evaluation: overall survival",
           file.path(OUT_FIG, "forest_CPTAC_cox.pdf"),
           xlim = c(0.7, 3.3), breaks = c(0.75, 1, 1.5, 2, 3), width = 8.4, height = 2.6,
           p_fun = function(p) formatC(p, format = "f", digits = 2),
           xlab = "Hazard ratio per 1 SD (95% CI, log scale)")

# 6.3 Risk score across stage and grade
box_df <- copy(d)
lab_stage <- box_df[, .N, by = stage_bin][order(stage_bin)]
lab_grade <- box_df[, .N, by = grade_bin][order(grade_bin)]
box_df[, stage_lab := factor(stage_bin, levels = levels(box_df$stage_bin),
                             labels = sprintf("%s\n(n=%d)", lab_stage$stage_bin, lab_stage$N))]
box_df[, grade_lab := factor(grade_bin, levels = levels(box_df$grade_bin),
                             labels = sprintf("%s\n(n=%d)", lab_grade$grade_bin, lab_grade$N))]
box_theme <- theme_pub() + theme(legend.position = "none", panel.grid.major.x = element_blank(),
                                 plot.title = element_text(hjust = 0.5, face = "bold", size = 11.5))
p_s <- ggplot(box_df, aes(x = stage_lab, y = RS, fill = stage_lab)) +
  geom_boxplot(width = 0.52, outlier.shape = NA, alpha = 0.9, linewidth = 0.45, colour = "grey25") +
  geom_jitter(width = 0.13, size = 0.7, alpha = 0.35, colour = "grey15") +
  scale_fill_manual(values = unname(PAL[c("blue", "red")])) +
  labs(title = "Risk score by FIGO stage", x = NULL, y = "Risk score (within-cohort z)",
       subtitle = sprintf("Wilcoxon P = %s", fmt_p(w_stage$p.value))) +
  box_theme
p_g <- ggplot(box_df, aes(x = grade_lab, y = RS, fill = grade_lab)) +
  geom_boxplot(width = 0.52, outlier.shape = NA, alpha = 0.9, linewidth = 0.45, colour = "grey25") +
  geom_jitter(width = 0.13, size = 0.7, alpha = 0.35, colour = "grey15") +
  scale_fill_manual(values = unname(PAL[c("blue", "red")])) +
  labs(title = "Risk score by tumour grade", x = NULL, y = "Risk score (within-cohort z)",
       subtitle = sprintf("Wilcoxon P = %s", fmt_p(w_grade$p.value))) +
  box_theme
p_box <- (p_s + p_g) + plot_annotation(
  title = "CPTAC-UCEC: risk score across clinical groups",
  theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 13)))
save_pdf(p_box, file.path(OUT_FIG, "box_RS_clinical.pdf"), width = 8.0, height = 4.2)

# 6.4 C-index comparison
cmp_plot <- copy(cmp)
cmp_plot[, cohort := factor(cohort, levels = rev(cohort))]
cmp_plot[, grp := ifelse(grepl("CPTAC", cohort), "CPTAC", "TCGA")]
cmp_plot[, lab := sprintf("%.3f", C_index)]
p_c <- ggplot(cmp_plot, aes(x = C_index, y = cohort, colour = grp)) +
  geom_vline(xintercept = 0.5, linetype = "dotted", colour = "grey50", linewidth = 0.45) +
  geom_errorbar(aes(xmin = CI_low, xmax = CI_high), width = 0.16, orientation = "y", linewidth = 0.75) +
  geom_point(size = 3) +
  geom_text(aes(label = lab), vjust = -0.85, hjust = 0.5, size = 3.2, colour = "grey15",
            show.legend = FALSE) +
  scale_colour_manual(values = c(TCGA = PAL[["navy"]], CPTAC = PAL[["red"]])) +
  scale_x_continuous(limits = c(0.2, 1), breaks = seq(0.3, 1, 0.1)) +
  labs(title = "Discrimination of the frozen risk score (OS)",
       x = "Harrell C-index (95% CI)", y = NULL) +
  theme_pub() +
  theme(legend.position = "none", panel.grid.major.y = element_blank())
save_pdf(p_c, file.path(OUT_FIG, "dotplot_Cindex_comparison.pdf"), width = 7.6, height = 3.3)
