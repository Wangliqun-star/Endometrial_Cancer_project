

if (!exists("PROJECT_ROOT")) source("config.R")
source(file.path(CODE_ROOT, "00_common.R"))

d <- read_analysis_cohort()
emat <- read_expression_subset()

d[, stage_f := factor(stage, levels = c("I", "II", "III", "IV"))]
d[, hist_non := as.integer(histology %in% c("Serous", "Other"))]
d[, age10 := age / 10]
d[, `:=`(stageII = as.integer(stage_f == "II"), stageIII = as.integer(stage_f == "III"),
         stageIV = as.integer(stage_f == "IV"))]

cen <- as.numeric(emat["CENPA", d$ID])
d[, cen_z := as.numeric(scale(cen))]
d_complete <- d[!is.na(age) & !is.na(stage_f) & histology != ""]

fit_u <- coxph(Surv(OS_time, OS) ~ cen_z, data = d)
su <- summary(fit_u)
fit_a <- coxph(Surv(OS_time, OS) ~ cen_z + age10 + stageII + stageIII + stageIV + hist_non,
               data = d_complete)
sa <- summary(fit_a)

med <- median(cen)
d[, cen_grp := as.integer(cen > med)]
sd_fit <- survdiff(Surv(OS_time, OS) ~ cen_grp, data = d)
lr_p <- pchisq(unname(sd_fit$chisq), df = 1, lower.tail = FALSE)
fit_g <- coxph(Surv(OS_time, OS) ~ cen_grp, data = d)
sg <- summary(fit_g)

n7 <- data.table(
  analysis = c("Univariable Cox (per 1 SD)", "Adjusted Cox (age, stage, histology)",
               sprintf("Median-cutoff KM/Cox (cut=%.2f)", med)),
  HR = round(c(su$conf.int[1, "exp(coef)"], sa$conf.int[1, "exp(coef)"],
               sg$conf.int[1, "exp(coef)"]), 3),
  CI_low = round(c(su$conf.int[1, "lower .95"], sa$conf.int[1, "lower .95"],
                   sg$conf.int[1, "lower .95"]), 3),
  CI_high = round(c(su$conf.int[1, "upper .95"], sa$conf.int[1, "upper .95"],
                    sg$conf.int[1, "upper .95"]), 3),
  p = signif(c(su$coefficients[1, "Pr(>|z|)"], sa$coefficients[1, "Pr(>|z|)"], lr_p), 3),
  n = c(fit_u$n, fit_a$n, fit_g$n),
  events = c(fit_u$nevent, fit_a$nevent, fit_g$nevent)
)
fwrite(n7, file.path(DIR_TABLES, "N7_CENPA_analysis.csv"))
print(n7)

# ---- Association of CENPA with clinicopathological features --------------------
stage_num <- as.integer(d$stage_f)
ct <- suppressWarnings(cor.test(cen, stage_num, method = "spearman", exact = FALSE))
w_stage <- wilcox.test(cen[stage_num >= 3], cen[stage_num <= 2], exact = FALSE)
n1w <- sum(stage_num >= 3)
n2w <- sum(stage_num <= 2)
z_stage <- (unname(w_stage$statistic) - n1w * n2w / 2) / sqrt(n1w * n2w * (n1w + n2w + 1) / 12)
w_hist <- wilcox.test(cen[d$histology %in% c("Serous", "Other")],
                      cen[d$histology == "Endometrioid"], exact = FALSE)
n1h <- sum(d$histology %in% c("Serous", "Other"))
n2h <- sum(d$histology == "Endometrioid")
z_hist <- (unname(w_hist$statistic) - n1h * n2h / 2) / sqrt(n1h * n2h * (n1h + n2h + 1) / 12)
n7a <- data.table(
  test = c("CENPA vs stage ordinal (Spearman)", "CENPA stage III-IV vs I-II (Wilcoxon)",
           "CENPA non-endometrioid vs endometrioid (Wilcoxon)"),
  stat = c(sprintf("rho=%.3f", unname(ct$estimate)), sprintf("z=%.3f", z_stage),
           sprintf("z=%.3f", z_hist)),
  p = signif(c(ct$p.value, w_stage$p.value, w_hist$p.value), 3)
)
fwrite(n7a, file.path(DIR_TABLES, "N7_CENPA_clinical_associations.csv"))
print(n7a)

# ---- Sequential Cox models of continuous CENPA expression ----------------------
d_agestage <- d[!is.na(age) & !is.na(stage_f)]
fit_as <- coxph(Surv(OS_time, OS) ~ cen_z + age10 + stageII + stageIII + stageIV,
                data = d_agestage)
sas <- summary(fit_as)
n7m <- data.table(
  model = c(sprintf("Univariable (n = %d)", fit_u$n),
            sprintf("+ Age, stage (n = %d)", fit_as$n),
            sprintf("+ Age, stage, histology (n = %d)", fit_a$n)),
  HR = round(c(su$conf.int[1, "exp(coef)"], sas$conf.int[1, "exp(coef)"],
               sa$conf.int[1, "exp(coef)"]), 3),
  CI_low = round(c(su$conf.int[1, "lower .95"], sas$conf.int[1, "lower .95"],
                   sa$conf.int[1, "lower .95"]), 3),
  CI_high = round(c(su$conf.int[1, "upper .95"], sas$conf.int[1, "upper .95"],
                    sa$conf.int[1, "upper .95"]), 3),
  p = signif(c(su$coefficients[1, "Pr(>|z|)"], sas$coefficients[1, "Pr(>|z|)"],
               sa$coefficients[1, "Pr(>|z|)"]), 3),
  n = c(fit_u$n, fit_as$n, fit_a$n),
  events = c(fit_u$nevent, fit_as$nevent, fit_a$nevent)
)
fwrite(n7m, file.path(DIR_TABLES, "N7_CENPA_continuous_models.csv"))
print(n7m)

forest_pdf(data.table(label = n7m$model, hr = n7m$HR, lo = n7m$CI_low,
                      hi = n7m$CI_high, p = n7m$p),
           "CENPA expression and overall survival: continuous Cox models",
           file.path(DIR_FIGURES, "N7_CENPA", "forest_CENPA_continuous_cox.pdf"),
           xlim = c(0.75, 2.05), breaks = c(0.8, 1.0, 1.25, 1.5, 1.75, 2.0),
           width = 8.6, height = 2.8)

# ---- Kaplan-Meier: CENPA median cutoff -----------------------------------------
km_pdf(data.table(OS_time = d$OS_time, OS = d$OS, grp = ifelse(d$cen_grp == 1, "High", "Low")),
       "CENPA expression (median cutoff) and overall survival",
       file.path(DIR_FIGURES, "N7_CENPA", "km_CENPA_median_cutoff.pdf"))

# ---- Boxplot: CENPA by FIGO stage ----------------------------------------------
box_df <- data.table(stage = factor(d$stage, levels = c("I", "II", "III", "IV")), cen = cen)
ns <- box_df[, .N, by = stage][order(stage)]
box_df[, stage_lab := factor(stage, levels = c("I", "II", "III", "IV"),
                             labels = sprintf("%s\n(n=%d)", ns$stage, ns$N))]
p_box <- ggplot(box_df, aes(x = stage_lab, y = cen, fill = stage_lab)) +
  geom_boxplot(width = 0.56, outlier.shape = NA, alpha = 0.9, linewidth = 0.45, colour = "grey25") +
  geom_jitter(width = 0.15, size = 0.55, alpha = 0.25, colour = "grey15") +
  scale_fill_manual(values = unname(PAL[c("blue", "teal", "coral", "red")])) +
  labs(title = "CENPA expression by FIGO stage", x = "FIGO stage",
       y = "CENPA expression (log2 TPM + 1)",
       subtitle = sprintf("Spearman rho = %.3f, P = %s", unname(ct$estimate), fmt_p(ct$p.value))) +
  theme_pub() +
  theme(legend.position = "none", panel.grid.major.x = element_blank())
save_pdf(p_box, file.path(DIR_FIGURES, "N7_CENPA", "box_CENPA_by_stage.pdf"),
         width = 6.2, height = 4.6)
